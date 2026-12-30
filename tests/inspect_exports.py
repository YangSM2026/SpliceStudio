"""Check exported PPTX files in a temporary directory after running tests/check.js."""
import sys
from pathlib import Path
import zipfile
from xml.etree import ElementTree
from pptx import Presentation
from pptx.enum.shapes import MSO_SHAPE_TYPE
folder=Path(sys.argv[1])
for name in ("15970","3623910","428001","2770879","ref"):
    p=folder/(name+".pptx")
    with zipfile.ZipFile(p) as z:
        assert not z.testzip()
        for f in z.namelist():
            if f.endswith((".xml",".rels")):ElementTree.fromstring(z.read(f))
    deck=Presentation(p)
    assert len(deck.slides)==1
    shapes=deck.slides[0].shapes
    assert len(shapes)>65
    assert all(s.shape_type!=MSO_SHAPE_TYPE.PICTURE for s in shapes)
    assert len({s.shape_id for s in shapes})==len(shapes)
    assert all(s.left>=0 and s.top>=0 and s.left+s.width<=deck.slide_width and s.top+s.height<=deck.slide_height for s in shapes)
    words=" ".join(s.text for s in shapes if s.has_text_frame)
    assert "SpliceStudio" in words and "CisTrace" not in words
    if name=="15970":assert "GT  →  AT" in words
    if name=="428001":assert "AG  →  GG" in words
    print("PASS",p.name,len(shapes),"native PowerPoint objects")
