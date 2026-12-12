"""Rebuild tables and illustrations in an empty directory. Original files stay intact."""
from pathlib import Path
import tempfile,sys,shutil,subprocess
import pandas as pd
import pymupdf as pdf
p=Path(__file__).resolve().parent
src=p/'source_data'
with tempfile.TemporaryDirectory() as temp:
 q=Path(temp);d=q/'source_data';d.mkdir()
 for a in list(src.glob('*.xlsx'))+list(src.glob('*.py'))+[src/'fetal_clone_reference.fa',src/'fetal_postnatal_cast_variants.tsv']:shutil.copyfile(a,d/a.name)
 for name in ['macro','extend','mixture','contrast','benchmark','pairing','check','audit','figures','verify_graphs']:
  r=subprocess.run([sys.executable,'-X','utf8','-B',name+'.py'],cwd=d,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
  if r.returncode:raise RuntimeError(r.stdout.decode(errors='replace')[-1500:])
  print('Ran',name,flush=True)
 assert {v.name for v in d.glob('*.tsv')}=={v.name for v in src.glob('*.tsv')}
 for path in src.glob('*.tsv'):
  pd.testing.assert_frame_equal(pd.read_table(path),pd.read_table(d/path.name),atol=1e-10,rtol=1e-10)
 print('Matched all',len(list(src.glob('*.tsv'))),'tables.')
 for path in (p/'figures').glob('*.pdf'):
  with pdf.open(path)as left,pdf.open(q/'figures'/path.name)as right:
   assert left[0].get_text().split()==right[0].get_text().split()
   print(path.name,'labels matched, identical at 144 dpi:',left[0].get_pixmap(dpi=144).samples==right[0].get_pixmap(dpi=144).samples)

