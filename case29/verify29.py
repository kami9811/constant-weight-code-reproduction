"""Independent, offline audit of the A(29,14,11) upper and lower endpoints."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile

def main():
 here=Path(__file__).resolve().parent
 with tempfile.TemporaryDirectory() as td:
  p=Path(td)
  for name in ('prepare_audit.py','audit_columns.cpp','lower29.py','lower29-source.txt','pair-separator.tsv'):
   (p/name).write_bytes((here/name).read_bytes())
  subprocess.run([sys.executable,'prepare_audit.py'],cwd=p,check=True)
  expected=[line.replace(' ','_')for line in (p/'29-partitions-3adic.txt').read_text().splitlines()]
  certs=(p/'pair-separator.tsv').read_text().splitlines()
  if [row.split()[0]for row in certs]!=expected or len(set(expected))!=304:raise RuntimeError('partition mismatch')
  subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','audit_columns.cpp','-o','verify'],cwd=p,check=True)
  verified=subprocess.check_output([str(p/'verify')],cwd=p,text=True).splitlines()
  if len(verified)!=304:raise RuntimeError('incomplete independent enumeration')
  for cert,line in zip(certs,verified):
   part,_,_,i,j=cert.split()
   if line.split()!=[part,i,j,'0']:raise RuntimeError('failed obstruction: '+cert)
  subprocess.run([sys.executable,'lower29.py'],cwd=p,check=True)
  print('A(29,14,11) upper and lower certificates verified.')
if __name__=='__main__':main()
