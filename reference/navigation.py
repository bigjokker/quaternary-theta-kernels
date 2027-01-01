"""Index the freshly typeset reference and check all its links and pages.
Run once after Tectonic with paper.aux and the TeX sources beside the PDF.
Requires PyMuPDF and pypdf. Use a separate build tree for rebuilding.
"""
from pathlib import Path
import csv, re
import pymupdf as pdf
import pypdf

HERE=Path(__file__).resolve().parent
SOURCE=HERE/'paper.pdf'
OUT=HERE/'paper-indexed.pdf'

def read(f):
    return f.read_text(encoding='utf-8-sig')

def labels():
    sources={}
    for tex in sorted(HERE.glob('*.tex')):
        for i,line in enumerate(read(tex).splitlines(),1):
            for label in re.findall(r'\\label\{([^}]+)\}',line):
                sources[label]=(tex.name,i)
    rows={}
    for label,number,key in re.findall(
            r'^\\newlabel\{([^}]+)\}\{\{([^}]*)\}\{\d+\}.*?\{(thm\.[0-9.]+)\}',
            read(HERE/'paper.aux'),re.M):
        filename,line=sources[label]
        require(key=='thm.'+number,key)
        # A few theorems have a second, historical label.
        rows.setdefault(key,{'Number':number,'Label':label,'TeX file':filename,'Line':line})
    require(len(rows)==374,'statement labels')
    return rows

def require(condition,message):
    if not condition:
        raise ValueError(message)

def scan_positions(doc,rows):
    result={}
    for n,page in enumerate(doc,1):
        for block in page.get_text('dict')['blocks']:
            for line in block.get('lines',[]):
                if abs(line['bbox'][0]-86.4)>1:
                    continue
                sp=line['spans'][0]
                txt=''.join(t['text'] for t in line['spans'])
                m=re.match(r'(Lemma|Theorem|Proposition|Corollary|Definition|Computation|Remark|Question|Example|Conjecture) (\d+\.\d+)(?!\d)',txt)
                key=None
                if m and ('Bold' in sp['font'] or m[1]=='Remark' and 'Italic' in sp['font']):
                    key='thm.'+m[2]
                    rows[key]['Type']=m[1]
                elif ('Bold' in sp['font'] and re.fullmatch(r'\d+(\.\d+){0,2}',sp['text'])
                      and (sp['size']>11.5 or sp['text'].count('.')==2)):
                    key='sub'*sp['text'].count('.')+'section.'+sp['text']
                if key is not None:
                    require(key not in result,key)
                    result[key]=(n,line['bbox'][1])
    require(len(result)==493 and set(rows)<=result.keys(),'heading count')
    return result

def collect(doc,node):
    kind,value=doc.xref_get_key(node,'Kids')
    if kind=='array':
        out={}
        for kid in re.findall(r'(\d+) 0 R',value):
            out.update(collect(doc,int(kid)))
        return out
    kind,value=doc.xref_get_key(node,'Names')
    require(kind=='array','unsupported PDF name tree')
    return {n:int(x) for n,x in re.findall(r'\(([\w:.*-]+)\)\s*(\d+) 0 R',value)}

def add(doc,obj):
    x=doc.get_new_xref()
    doc.update_object(x,obj)
    return x

def fix_names(doc,positions):
    catalog=int(doc.xref_get_key(doc.pdf_catalog(),'Names')[1].split()[0])
    root=int(doc.xref_get_key(catalog,'Dests')[1].split()[0])
    old=doc.resolve_names()
    names=collect(doc,root)
    require(set(names)==set(old),'original name tree not fully decoded')
    changed=[]
    for k,(number,y) in positions.items():
        if k not in old or old[k]['page']+1!=number:
            pg=doc[number-1]
            names[k]=add(doc,f'[ {pg.xref} 0 R /XYZ 72 {pg.rect.height-y+14:.3f} null ]')
            changed.append(k)
    keys=sorted(names)
    refs=[]
    for i in range(0,len(keys),48):
        group=keys[i:i+48]
        body=' '.join(f'({n}) {names[n]} 0 R' for n in group)
        node=add(doc,f'<< /Limits [({group[0]}) ({group[-1]})] /Names [{body}] >>')
        refs.append(f'{node} 0 R')
    doc.xref_set_key(catalog,'Dests',str(add(doc,'<< /Kids ['+' '.join(refs)+'] >>'))+' 0 R')
    return sorted(set(names)-set(old)),sorted(set(changed)&set(old))

def outline(doc,positions,rows):
    sections={x[3].get('nameddest'):(x[0],x[1],x[2]) for x in doc.get_toc(False)}
    require('four.1' in sections,'Rebuild the plain PDF before indexing it.')
    titles={'subsection.6.6':'Planes of determinant p²D₀','subsection.6.8':'Planes of determinant d²D₀',
            'subsubsection.7.15.9':'The primes with χd(p) = −1',
            'subsubsection.7.23.3':'The local genus in the tree of M₂(K ⊗ Qℓ)'}
    table_titles=['Data for Proposition 6.9','Seed coordinate for 11a','Product law across levels',
                  'Four classes of determinant 605','Six elliptic curves and twelve points','Runs of law_check.py']
    toc=[[1,'Title and abstract',1,40]]
    for key,txt in [('thm.10.1','The example of determinant 605'),
                    ('thm.7.164','Signed product law'),
                    ('thm.7.65','Orbit identity for all determinants'),
                    ('subsection.11.2','Reproduction commands')]:
        page,y=positions[key]
        toc.append([2,txt,page,y-14])
    for key in ('four.1','map.1'):
        toc.append([*sections[key],40])
    depth=1
    for k,(n,y) in sorted(positions.items(),key=lambda item:item[1]):
        if k in sections:
            depth,title,_=sections[k]
            if k in titles:
                title=k.partition('.')[2]+' '+titles[k]
            toc.append([depth,title,n,y-14])
        else:
            row=rows[k]
            toc.append([depth+1,row['Type']+' '+row['Number'],n,y-14])
    for key in ('notes.1','biblio.1'):
        depth,title,n = sections[key]
        matches = doc[n-1].search_for(title)
        require(matches, title)
        toc.append([depth,title,n,matches[0].y0-14])
    for i,title in enumerate(table_titles,1):
        n=doc.resolve_names()[f'table.{i}']['page']+1
        y=doc[n-1].search_for(f'Table {i}:')[0].y0-14
        if i==1:
            toc.append([1,'Tables',n,y])
        toc.append([2,f'{i}   {title}',n,y])
    return toc

def main():
    rows=labels()
    with pdf.open(SOURCE) as doc:
        positions=scan_positions(doc,rows)
        toc=outline(doc,positions,rows)
        missing,shifted=fix_names(doc,positions)
        doc.set_toc(toc,collapse=1)
        doc.save(OUT,garbage=1,deflate=True)
    # Verify the saved PDF in two parsers, starting from new document handles.
    a,b=pdf.open(SOURCE),pdf.open(OUT)
    pa,pb=[pypdf.PdfReader(str(x)) for x in (SOURCE,OUT)]
    before,after=pa.named_destinations,pb.named_destinations
    require(len(a)==len(b),'page count')
    require(set(before)<=set(after) and set(after)==set(b.resolve_names()),'destinations')
    for key,(pg,_) in positions.items():
        require(pb.get_destination_page_number(after[key])+1==pg,key)
    links=0
    for i,(old,new) in enumerate(zip(a,b),1):
        require(old.get_text()==new.get_text(),('text',i))
        require(old.get_pixmap(dpi=96,alpha=False).digest==new.get_pixmap(dpi=96,alpha=False).digest,('render',i))
        require(len(old.get_links())==len(new.get_links()),('links',i))
        for x,y in zip(old.get_links(),new.get_links()):
            if x['kind'] in (1,4):
                links+=1
                key=x.get('nameddest')
                require(key==y.get('nameddest') and key in after and 0<=y['page']<len(b),key)
                require(y['page']==pb.get_destination_page_number(after[key]),key)
            else:
                require(x.get('uri')==y.get('uri'),'URL')
    orig=[[l,t,n] for l,t,n,_ in toc]
    require(b.get_toc()==orig,'bookmark hierarchy')
    print(len(a),'page images and text layers unchanged.',len(toc),'bookmarks.',links,'internal links verified.')
    print('Added destinations',missing,'corrected destinations',shifted)
    a.close()
    b.close()
    pa.close()
    pb.close()
    with (HERE/'statements.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['Page','Type','Number','Label','TeX file','Line'],lineterminator='\n')
        w.writeheader()
        for k,row in rows.items():
            w.writerow({'Page':positions[k][0],**row})
    OUT.replace(SOURCE)

if __name__=='__main__':
    main()
