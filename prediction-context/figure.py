"""Render the two descriptive checks in comparison.svg from the analysis CSVs."""
from pathlib import Path
import csv

ROOT = Path(__file__).resolve().parent
def rows(path):
    with (ROOT/path).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))

pairs = rows("rna/comparison.csv")
scores = rows("proteins/sensitivity.csv")
ink, muted, green, orange, blue = "#102e42", "#465e70", "#076f65", "#9d4915", "#425aa2"
svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 482" role="img" aria-labelledby="title">',
       '<title id="title">U1 base distances and discordant flags in three human proteins</title>',
       '<rect width="1000" height="482" rx="22" fill="#f5f8fa"/>',
       '<path d="M500 32V450" stroke="#c7d6dd"/>',
       '<g font-family="Arial,sans-serif">']

def label(x, y, text, size=17, color=ink, weight=400, anchor="start"):
    svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{color}" text-anchor="{anchor}">{text}</text>')

label(32,43,"01    U1 RNA   /   6SNJ",17,green,700)
label(32,80,"One pair lies far apart",26,ink,700)
label(32,110,"N1 to N3 distance across 18 bound models",17,muted)
for value in (0, 5, 10, 15, 20):
    x = 168 + 12*value
    svg.append(f'<path d="M{x} 130V402" stroke="#d8e3e8"/>')
    label(x,426,str(value),15,muted,400,"middle")
label(451,426,"Å",16,muted)
for i,row in enumerate(pairs):
    y = 146+24*i
    a,b = row["bases"]
    color = green if int(row["compatible_models_3.5_A"])==18 else orange
    label(32,y+5,f'{a}{row["B_auth_i"]} · {b}{row["B_auth_j"]}',16,color,600)
    x,z = (168+12*float(row[key]) for key in ("central_min_A","central_max_A"))
    svg.append(f'<path d="M{x:.3f} {y}H{z:.3f}" stroke="{color}" stroke-width="8" stroke-linecap="round"/>')
label(32,459,"Lines show ranges. Short ranges appear as dots.",16,muted)
label(530,43,"02    AlphaFold DB   /   DR-BERT",17,green,700)
label(530,80,"The cutoff changes the ranking",26,ink,700)
label(530,110,"Fraction with exactly one flag, DR-BERT &gt; 0.5",17,muted)
for block,cut in enumerate((70,50)):
    top = 148 + block*156
    label(530,top,f"pLDDT &lt; {cut}",17,ink,700)
    for i,protein in enumerate(("FUS","TDP-43","hnRNPA1")):
        r, = (r for r in scores if r["protein"]==protein and int(r["plddt_lt"])==cut and float(r["dr_gt"])==.5)
        pct = float(r["discordant_pct"])
        assert 0 <= pct <= 16
        color = (green,blue,muted)[i]
        y = top + 33 + i*36
        label(530,y+5,protein,17,ink,500)
        for width,fill in ((240,"#dfe8ed"),(15*pct,color)):
            svg.append(f'<rect x="637" y="{y-6}" width="{width:.3f}" height="12" rx="6" fill="{fill}"/>')
        label(966,y+5,f"{pct:.2f}%",17,color,600,"end")
label(530,459,"The denominator is each full protein sequence.",16,muted)
svg.append("</g></svg>")
(ROOT/"comparison.svg").write_text("\n".join(svg)+"\n",encoding="utf-8")
