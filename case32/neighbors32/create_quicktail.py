from pathlib import Path
s=Path('quickscreen.py').read_text();s=s.replace('out=path.open(\'a\') if action==\'build\' else None;',"""lane=int(environ['CW_LANE']);tasks=[int(s)for s in environ['CW_BRANCHES'].split(',')];out=Path(f'tail-{self.j}-{lane}.jsonl').open('a');""")
s=s.replace("if out:out.write","if out and key:out.write").replace("if action=='build'and key in logs:return False","if len(key)==1 and key[0][0] not in tasks:return False\n        if action=='build'and key in logs:return False")
Path('quicktail.py').write_text(s)
