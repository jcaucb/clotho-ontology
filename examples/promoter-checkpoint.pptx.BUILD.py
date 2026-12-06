"""Build examples/promoter-checkpoint.pptx, the worked example of pptx.text."""
from pptx import Presentation
from pptx.util import Inches, Pt

prs = Presentation()
blank = prs.slide_layouts[6]
title_layout = prs.slide_layouts[0]

s = prs.slides.add_slide(title_layout)
s.shapes.title.text = "Promoter checkpoint"
s.placeholders[1].text = "Narration in the notes; watch in Presenter View"
s.notes_slide.notes_text_frame.text = (
    "This deck is the worked example of pptx.text. It is synthetic: no student work, no "
    "laboratory data. Its shape copies a real issued labsheet - a narrated title slide, a "
    "diagram whose labels are scattered text boxes, and a table of what to measure.")

# A diagram slide: labels placed out of file order on purpose, so reading order has to be computed.
s = prs.slides.add_slide(blank)
def label(text, left, top):
    box = s.shapes.add_textbox(Inches(left), Inches(top), Inches(2), Inches(0.4))
    box.text_frame.text = text
    box.text_frame.paragraphs[0].runs[0].font.size = Pt(16)
for text, left, top in [("mRNA", 1.0, 4.5), ("-35   -10", 2.0, 3.2),
                        ("Terminator", 6.5, 2.4), ("Transcription in E. coli", 0.6, 0.5),
                        ("CDS", 4.0, 2.4), ("RBS", 3.0, 3.9), ("Promoter", 1.2, 2.4)]:
    label(text, left, top)
s.notes_slide.notes_text_frame.text = (
    "The seven labels above are added to the file in this order: mRNA, -35/-10, Terminator, the "
    "heading, CDS, RBS, Promoter. Read in file order they are nonsense. Read down the slide and "
    "then across - which is what --order position does, and the default - they come out as the "
    "heading, then Promoter, CDS, Terminator, then -35/-10, RBS, then mRNA.")

s = prs.slides.add_slide(blank)
box = s.shapes.add_textbox(Inches(0.6), Inches(0.4), Inches(6), Inches(0.6))
box.text_frame.text = "What to record for each clone"
rows, cols = 4, 3
table = s.shapes.add_table(rows, cols, Inches(0.6), Inches(1.3), Inches(8), Inches(2.4)).table
data = [["Clone", "OD600", "RFU/OD"],
        ["pP6-470B", "0.84", "1.04"],
        ["pP6-470C", "0.79", "1.58"],
        ["pJ01 control", "0.81", "1.00"]]
for r in range(rows):
    for c in range(cols):
        table.cell(r, c).text = data[r][c]
s.notes_slide.notes_text_frame.text = (
    "Read every well twice and average. The control is what the other numbers are relative to.")

prs.save("examples/promoter-checkpoint.pptx")
print("wrote examples/promoter-checkpoint.pptx")
