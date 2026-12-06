"""Draw the atlas as accessible, editable vector artwork without external assets."""

from html import escape

from fetch import runs

INK, MUTED, TEAL, ORANGE, RULE = "#142e40", "#476171", "#096962", "#ad4618", "#cfdbdc"


def draw(snapshot, stats):
    width, height = 1060, 890
    desc = " ".join(
        f"{s['protein']} has {s['observed']} of {s['length']} residues observed, "
        f"{s['at_or_above']} at pLDDT 70 or higher and {s['both']} in both sets."
        for s, _, _ in stats
    )
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
        '<title id="title">Experimental coverage and AlphaFold confidence in three human RNA-binding proteins</title>',
        f'<desc id="desc">Green bars show the union of observed PDB positions. Orange lines show per-residue pLDDT. {escape(desc)}</desc>',
        "<metadata>Adapted from AlphaFold DB, © DeepMind Technologies Limited (2021), CC BY 4.0, https://creativecommons.org/licenses/by/4.0/. Sources and changes are documented in README.md and snapshot.json.</metadata>",
        "<style>text{font-family:Arial,Helvetica,sans-serif;font-variant-numeric:tabular-nums}.title{font-family:Georgia,serif}</style>",
        '<rect width="100%" height="100%" fill="#fff"/>',
    ]

    def text(x, y, s, size=15, color=INK, weight=400, anchor="start", extra=""):
        out.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}" {extra}>{escape(str(s))}</text>'
        )

    def rect(x, y, w, h, color):
        out.append(
            f'<rect x="{x:.2f}" y="{y:.1f}" width="{w:.2f}" height="{h:.1f}" fill="{color}"/>'
        )

    def line(x, y, xx, yy, color=RULE, extra=""):
        out.append(
            f'<path d="M{x:.1f} {y:.1f}L{xx:.1f} {yy:.1f}" stroke="{color}" {extra}/>'
        )

    text(
        36, 40, "HUMAN RNA-BINDING PROTEINS", 14, TEAL, 700, extra='letter-spacing="2"'
    )
    text(
        36,
        84,
        "Where do experimental structures cover the sequence?",
        35,
        extra='class="title"',
    )
    text(
        36,
        116,
        "Each row follows the full canonical protein. A position counts once even if several structures contain it.",
        18,
        MUTED,
    )
    rect(36, 142, 28, 11, TEAL)
    text(74, 153, "Observed in at least one PDB entry", 16)
    line(391, 148, 419, 148, ORANGE, 'stroke-width="3"')
    text(429, 153, "AlphaFold local confidence (pLDDT)", 16)
    line(764, 148, 792, 148, MUTED, 'stroke-dasharray="5 4"')
    text(802, 153, "Threshold of 70", 16)
    x0 = 202
    step = 606 / max(s["length"] for s, _, _ in stats)
    models = set()
    for j, (s, _, rows) in enumerate(stats):
        y = 180 + 204 * j
        n = s["length"]
        end = x0 + step * n
        t = snapshot["targets"][s["accession"]]
        models.add(str(t["version"]))
        out.append(
            f'<g id="{s["accession"]}"><title>{s["protein"]}, residues 1 to {n}</title>'
        )
        line(36, y, 1024, y)
        text(36, y + 42, s["protein"], 26, INK, 700)
        text(36, y + 68, s["accession"], 16, MUTED)
        text(36, y + 100, f"{n} residues", 15)
        text(36, y + 123, f"{s['entries']} PDB entries", 15)
        rect(x0, y + 25, n * step, 14, "#e8eeee")
        for a, b in runs(r["position"] for r in rows if r["observed"]):
            rect(x0 + (a - 1) * step, y + 25, (b - a + 1) * step, 14, TEAL)
        top, bottom = y + 55, y + 155
        for i in [1] + [k for k in range(100, n, 100) if n - k >= 36] + [n]:
            x = x0 + (i - 0.5) * step
            line(x, top, x, bottom, "#e5ebeb")
            text(x, bottom + 22, i, 14, MUTED, anchor="middle")
        for v in (0, 70, 100):
            h = bottom - v
            line(
                x0,
                h,
                end,
                h,
                MUTED if v == 70 else RULE,
                'stroke-dasharray="5 4"' if v == 70 else "",
            )
            text(x0 - 10, h + 5, v, 14, MUTED, anchor="end")
        coords = " ".join(
            f"{x0 + (i + 0.5) * step:.1f},{bottom - score:.2f}"
            for i, score in enumerate(t["plddt"])
        )
        out.append(
            f'<polyline points="{coords}" fill="none" stroke="{ORANGE}" stroke-width="1.85" stroke-linejoin="round"/>'
        )
        for k, (label, key, color) in enumerate(
            [
                ("Observed", "observed", TEAL),
                ("pLDDT ≥ 70", "at_or_above", ORANGE),
                ("Observed below 70", "observed_below", INK),
            ]
        ):
            h = y + 37 + k * 54
            text(855, h, label, 15, color, 600)
            text(855, h + 24, f"{s[key]} / {n}", 20, INK, 600)
            text(1024, h + 24, f"{100 * s[key] / n:.1f}%", 15, MUTED, anchor="end")
        out.append("</g>")
    text(505, 805, "Canonical residue position", 16, INK, anchor="middle")
    line(36, 824, 1024, 824)
    date = snapshot["retrieved_utc"][:10]
    text(
        36,
        850,
        f"UniProt   /   PDB via PDBe SIFTS   /   AlphaFold DB v{', '.join(sorted(models))}     ·     Retrieved {date}",
        14,
        MUTED,
    )
    text(
        36,
        873,
        "Adapted AlphaFold confidence data © DeepMind Technologies Limited (2021), CC BY 4.0. Independent AI-assisted analysis.",
        13,
        MUTED,
    )
    return "\n".join(out + ["</svg>", ""])
