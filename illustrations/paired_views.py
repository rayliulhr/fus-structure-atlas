"""Render the FUS ribbon and surface against the same RNA, camera and crop."""

import argparse
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory

from views import HERE, ROTATIONS, SETTINGS, coordinates, manifest, verify

CODE = "6SNJ"
SIZE = 1700
REFERENCE = {
    "fus-fold.webp": "643d06db6d4b7cfc3997f26f779b9161a6e876f6e99a813e63cf0a399c1521eb",
    "fus-surface.webp": "f0c91a3e9daca78e6d3bc6750400705e7a9da89ec41852f6419f5f00ff354e61",
}


def render(path, output):
    from PIL import Image
    from pymol import cmd

    cmd.reinitialize()
    cmd.load(str(path), "ensemble")
    if cmd.count_states("ensemble") < 2:
        raise ValueError("Expected the deposited 6SNJ ensemble")
    cmd.create("fus", "ensemble and polymer.protein", 1, 1)
    cmd.create("rna", "ensemble and polymer.nucleic", 1, 1)
    cmd.delete("ensemble")
    cmd.remove("hydro")
    if not cmd.count_atoms("fus") or not cmd.count_atoms("rna"):
        raise ValueError("Expected both FUS and RNA in model 1")
    cmd.hide("everything")
    for setting, value in SETTINGS.items():
        cmd.set(setting, value)
    cmd.set("ambient", 0.36)
    cmd.set("direct", 0.53)
    cmd.set("specular", 0.25)
    cmd.set("surface_quality", 1)
    cmd.set("ray_trace_mode", 0)
    cmd.set_color("cerulean", [0.21, 0.69, 0.86])
    cmd.set_color("golden", [1, 0.62, 0.17])
    cmd.color("cerulean", "fus")
    cmd.color("golden", "rna")
    cmd.show("cartoon", "all")
    cmd.show("sticks", "rna")
    cmd.set("stick_radius", 0.24)
    cmd.orient("all")
    for axis, angle in zip("xyz", ROTATIONS[CODE]):
        cmd.turn(axis, angle)
    cmd.turn("z", -20)
    cmd.zoom("all", buffer=5, complete=1)

    images = {}
    bounds = []
    with TemporaryDirectory() as tmp:
        for view in ("fold", "surface"):
            if view == "surface":
                cmd.hide("cartoon", "fus")
                cmd.show("surface", "fus")
            png = Path(tmp) / f"{view}.png"
            cmd.png(str(png), width=SIZE, height=SIZE, ray=1, quiet=1)
            with Image.open(png) as source:
                image = source.convert("RGBA")
            box = image.getchannel("A").getbbox()
            if not box or min(box[0], box[1], SIZE - box[2], SIZE - box[3]) <= 0:
                raise ValueError(f"Empty or clipped {view} image")
            bounds.append(box)
            images[view] = image

    # A shared crop keeps each projected atom in place when the reader switches views.
    left, top, right, bottom = zip(*bounds)
    crop = min(left), min(top), max(right), max(bottom)
    for view, image in images.items():
        framed = image.crop(crop)
        framed.thumbnail((1280, 1040), Image.Resampling.BICUBIC)
        framed.save(output / f"fus-{view}.webp", quality=93, method=6)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "generated",
                        help="cache and output directory")
    parser.add_argument("--offline", action="store_true",
                        help="require a matching cached 6SNJ.cif")
    parser.add_argument("--strict", action="store_true",
                        help="require both WebP files to match the reference hashes")
    args = parser.parse_args()
    output = args.output.resolve()
    if output in (HERE, HERE / "previews"):
        parser.error("Choose a separate output directory")
    output.mkdir(parents=True, exist_ok=True)
    expected = manifest("coordinates.sha256")[f"{CODE}.cif"]
    path = coordinates(CODE, output, expected, args.offline)
    render(path, output)
    for name, digest in REFERENCE.items():
        data = (output / name).read_bytes()
        actual = hashlib.sha256(data).hexdigest()
        print(name, actual, "match" if actual == digest else "different bytes")
        if args.strict:
            verify(data, digest, name)


if __name__ == "__main__":
    main()
