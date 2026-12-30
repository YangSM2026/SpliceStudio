"""Bundle the local app. No remote assets are referenced by the runtime."""
from pathlib import Path
import json

def read(path):
    return Path(path).read_text(encoding="utf8")
def payload(x):
    return json.dumps(x,ensure_ascii=True,separators=(",",":")).replace("<",r"\u003c")

page=read("src/index.html")
for key,val in {"STYLE":read("src/style.css"),"ENGINE":read("src/engine.js"),"APP":read("src/app.js"),
    "EXPORTS":read("src/export.js"),"PPT":payload(json.loads(read("src/blank.json"))),
    "DATA":payload({"vcf":read("examples/ClinVar.vcf"),"fasta":read("examples/RefSeq.fa"),
                    "validation":json.loads(read("tests/mfass.json"))}),
    "REF":read("data/grch38.json")}.items():
    assert page.count("/*"+key+"*/")==1
    assert "</script" not in val.lower()
    page=page.replace("/*"+key+"*/",val)
Path("dist").mkdir(exist_ok=True)
Path("dist/index.html").write_text(page,encoding="utf8")
print("SpliceStudio",len(page.encode()),"bytes")
