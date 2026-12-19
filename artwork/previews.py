from engine import dest
import pypdfium2 as pdfium
import sys
for n in sys.argv[1:]:
    doc=pdfium.PdfDocument(dest/(n+'.pdf'))
    p=doc[0]
    assert len(doc)==1 and not any(ob.type==3 for ob in p.get_objects())
    w,h=p.get_size()
    im=p.render(scale=(7500-.015)/w).to_pil().convert('RGB')
    assert im.width==7500
    im.save(dest/(n+'.png'),dpi=(1000,1000),compress_level=5)
    p.close()
    doc.close()
