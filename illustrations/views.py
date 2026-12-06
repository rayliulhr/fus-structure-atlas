"""Fetch checksum-pinned mmCIF coordinates and render the first deposited NMR model."""
import argparse
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
ROTATIONS = {"6SNJ": (18, 158, -18), "4BS2": (-20, 15, 12), "5MPG": (10, 174, 18)}
SIZE = 1450
SETTINGS = dict(
    cartoon_nucleic_acid_mode=1, cartoon_ladder_mode=0, cartoon_ring_mode=0,
    cartoon_fancy_helices=1, cartoon_loop_radius=0.34, cartoon_smooth_loops=1,
    cartoon_sampling=13, ray_opaque_background=0, opaque_background=0,
    ray_shadows=1, ambient=0.42, direct=0.6, specular=0.23, shininess=24,
    depth_cue=0, ray_trace_fog=0, orthoscopic=1, antialias=1, max_threads=3,
)


def manifest(name):
    lines = (HERE / name).read_text(encoding="ascii").splitlines()
    return {path: digest for digest, path in (line.split(maxsplit=1) for line in lines)}


def verify(data, expected, label):
    actual = hashlib.sha256(data).hexdigest()
    if actual != expected:
        raise ValueError(f"{label}: expected {expected}, found {actual}")


def coordinates(code, directory, expected, offline):
    path = directory / f"{code}.cif"
    if path.exists():
        verify(path.read_bytes(), expected, path)
        return path
    if offline:
        raise FileNotFoundError(path)
    url = f"https://files.rcsb.org/download/{code}.cif"
    with urlopen(url, timeout=90) as response:
        data = response.read()
        print(code, response.headers.get("Date"), url, flush=True)
    verify(data, expected, url)
    path.write_bytes(data)
    return path


def render(code, path, output, all_views):
    from PIL import Image
    from pymol import cmd

    cmd.reinitialize()
    cmd.load(str(path), "ensemble")
    if cmd.count_states("ensemble") < 2:
        raise ValueError(f"{code}: expected an ensemble")
    cmd.create("model1", "ensemble", 1, 1)
    cmd.delete("ensemble")
    cmd.remove("not (polymer.protein or polymer.nucleic) or hydro")
    if not all(cmd.count_atoms(s) for s in ("polymer.protein", "polymer.nucleic")):
        raise ValueError(f"{code}: missing a polymer")
    cmd.hide("everything")
    cmd.show("cartoon", "polymer")
    cmd.set_color("ice", [0.33, 0.75, 1.0])
    cmd.set_color("honey", [1.0, 0.66, 0.22])
    cmd.color("ice", "polymer.protein")
    cmd.color("honey", "polymer.nucleic")
    cmd.show("sticks", "polymer.nucleic")
    cmd.set("stick_radius", 0.19)
    for setting, value in SETTINGS.items():
        cmd.set(setting, value)
    cmd.orient("all")
    for axis, angle in zip("xyz", ROTATIONS[code]):
        cmd.turn(axis, angle)
    cmd.zoom("all", buffer=5, complete=1)

    # All four views determine one scale for this entry, even for a single preview.
    images = []
    with TemporaryDirectory() as tmp:
        for i in range(4):
            png = Path(tmp) / f"{code}-{i}.png"
            cmd.png(str(png), width=SIZE, height=SIZE, ray=1, quiet=1)
            with Image.open(png) as source:
                image = source.convert("RGBA")
            box = image.getchannel("A").getbbox()
            if not box or min(box[0], box[1], SIZE - box[2], SIZE - box[3]) <= 0:
                raise ValueError(f"{code}, view {i}: empty or clipped image")
            images.append(image.crop(box))
            cmd.turn("y", 90)

    scale = min(1080 / max(i.width for i in images), 900 / max(i.height for i in images), 1.0)
    for i, image in enumerate(images if all_views else images[:1]):
        size = round(image.width * scale), round(image.height * scale)
        scaled = image.resize(size, Image.Resampling.LANCZOS)
        scaled.save(output / f"{code}-{i}.webp", quality=91, method=5)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "generated", help="cache and output directory")
    parser.add_argument("--offline", action="store_true", help="require cached, matching CIF files")
    parser.add_argument("--fetch-only", action="store_true", help="verify inputs without loading PyMOL")
    parser.add_argument("--all-views", action="store_true", help="also save the three rotated views")
    parser.add_argument("--strict", action="store_true", help="require byte-identical regenerated previews")
    args = parser.parse_args()
    out = args.output.resolve()
    if out in (HERE, HERE / "previews"):
        parser.error("Choose a separate output directory")
    out.mkdir(parents=True, exist_ok=True)
    inputs = manifest("coordinates.sha256")
    previews = manifest("previews.sha256")
    for code in ROTATIONS:
        name = f"{code}-0.webp"
        ref = f"previews/{name}"
        verify((HERE / ref).read_bytes(), previews[ref], ref)
        path = coordinates(code, out, inputs[f"{code}.cif"], args.offline)
        if args.fetch_only:
            continue
        render(code, path, out, args.all_views)
        data = (out / name).read_bytes()
        if args.strict:
            verify(data, previews[ref], name)
        match = hashlib.sha256(data).hexdigest() == previews[ref]
        print(name, "matches preview" if match else "different bytes, inspect rendering", flush=True)


if __name__ == "__main__":
    main()
