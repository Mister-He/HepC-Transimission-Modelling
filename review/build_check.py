"""Isolate the paper build and compare distributions. Run from repository root."""
import hashlib, json, shutil, subprocess, tempfile, zipfile
from pathlib import Path
from xml.etree import ElementTree
root = Path.cwd()
paper = root/'docs/result'
files = json.loads((paper/'provenance.json').read_text())
tracked = set(subprocess.check_output(['git','ls-files'],text=True).splitlines())
print('inputs, untracked', len(files), sorted(set(files)-tracked))
for path, wanted in files.items():
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==wanted, path
with tempfile.TemporaryDirectory(dir=root/'review') as tree:
    base=Path(tree)
    out=base/'docs/result'
    out.mkdir(parents=True)
    for name in ('output','figures'):
        (base/name).symlink_to(root/name,target_is_directory=True)
    for name in ('references.bib','plos.csl'):
        shutil.copy(root/'docs'/name,base/'docs'/name)
    for name in ('Manuscript.md','Supplementary Information.md','model.tex','build.py','review.py','paired-outcomes.csv.gz'):
        shutil.copy(paper/name,out/name)
    subprocess.run(['python3','-B','docs/result/build.py'],cwd=base,check=True)
    def extract(p):
        if p.suffix=='.pdf':
            return subprocess.check_output(['pdftotext',str(p),'-'])
        if p.suffix=='.docx':
            with zipfile.ZipFile(p) as doc:
                return list(ElementTree.fromstring(doc.read('word/document.xml')).itertext())
        return p.read_bytes()
    for name in ('results-ledger.tsv','provenance.json','Manuscript.md','Supplementary Information.md','model.png','burden.png','allocation.png','Manuscript.pdf','Supplementary Information.pdf','Manuscript.docx','Supplementary Information.docx'):
        print(name, 'same text' if name.endswith(('.pdf','.docx')) else 'same bytes',extract(paper/name)==extract(out/name))
