"""Replay a full graph with direct arbitrary-precision local square-class tests."""
from pathlib import Path
import os, sys
here=Path(__file__).resolve().parent
target=here.parent/"neighbors32"
sys.path[:0]=[str(target),str(target.parent),str(here)]
os.chdir(target)
from reference_local import reference
import quickscreen
quickscreen.allowed_local=reference
for j in map(int,sys.argv[1:]):
    quickscreen.Frame(j).run(14400,"verify")
