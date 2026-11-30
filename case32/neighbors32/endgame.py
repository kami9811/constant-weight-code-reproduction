"""Run the last continuation after its prior writer shows TIME, then replay."""
import time,sys,subprocess,json,hashlib
from pathlib import Path
j=int(sys.argv[1]);src=Path(f'quick-run-{j}.log');end=time.monotonic()+95
while time.monotonic()<end:
 s=src.read_text()
 if ' build False 'in s:break
 if ' build TIME 'in s:
  with Path(f'continued-{j}.log').open('w')as log:subprocess.run([sys.executable,'quickscreen.py','build','155',str(j)],stdout=log,stderr=log)
  break
 time.sleep(1)
