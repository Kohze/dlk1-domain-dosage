from pathlib import Path
import tempfile,subprocess,re,shutil,sys,json
import pymupdf as pdf
def go(folder):
 with tempfile.TemporaryDirectory()as wd:
  w=Path(wd);(w/'figures').mkdir()
  for pat in ['*.tex','figure*.pdf','figures/*.pdf']:
   for q in folder.glob(pat):shutil.copyfile(q,w/q.relative_to(folder))
  tex=(folder/'article.tex').read_text(encoding="utf-8")
  compiler='xelatex' if '\\special{pdf:docinfo' in tex else 'lualatex'
  prev=None
  for i in range(5):
   proc=subprocess.run([compiler,'-interaction=nonstopmode','-halt-on-error','article.tex'],cwd=w,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
   log=(w/'article.log').read_text(encoding='utf-8',errors='replace') if (w/'article.log').exists()else proc.stdout.decode('utf8','replace')
   (folder/'compile.txt').write_text(log,encoding='utf-8')
   if proc.returncode:
    print(folder.name,proc.stdout.decode('utf8','replace')[-820:]);return False
   aux=(w/'article.aux').read_bytes()
   if prev==aux and 'Rerun to get' not in log:break
   prev=aux
  warns=[x for x in log.splitlines()if re.search('Overfull|Missing character|undefined|multiply defined|Float too large|Warning: Citation|Rerun to get',x)]
  print(folder.name,'issues',len(warns),warns[:8],flush=True)
  with pdf.open(w/'article.pdf')as doc:
   meta=doc.metadata;meta['author']='Robin Gounder and Samuel Schmidt'
   title=re.search(r'\\title\{(?:\\vspace\{.*?\})?(.+)\}',tex)[1]
   meta['title']=title.replace('\\emph{','').replace('}','').replace('\\\\',' ')
   meta['keywords']=re.search(r'(?:pdfkeywords=\{|\\articlekeywords\}\{|\\textbf\{Keywords\}\\quad )([^}\n]+)',tex)[1].rstrip('.')
   doc.set_metadata(meta)
   print(len(doc),'pages',sum(len(p.get_links()) for p in doc),'links',[(p.number+1,len(p.get_text()))for p in doc if len(p.get_text())<420][:13],flush=True)
   assert not any(pg.get_links() or '??'in pg.get_text()for pg in doc)
   doc.save(w/'done.pdf',garbage=4,deflate=True)
  shutil.copyfile(w/'done.pdf',folder/'article.pdf')
  return True
if __name__=='__main__':
 assert go(Path(__file__).resolve().parent)

