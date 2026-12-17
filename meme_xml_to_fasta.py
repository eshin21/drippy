#!/usr/bin/env python3
"""
Convert MEME XML output into aligned-site FASTA files (stdlib only).

Each <motif> becomes one FASTA file holding its <contributing_site> sequences,
i.e. the same aligned sites that Bio.motifs.parse(handle, "meme") builds a
motif from. FASTA output feeds drippy.load_motif's .fas branch directly.

Usage:
    python meme_xml_to_fasta.py INPUT [INPUT ...] -o OUT_DIR [--first-only]

INPUT may be .xml files or directories (searched recursively for *.xml).

Output names: <label>_motif<N>.fas   (label = the XML's folder name, e.g. meme_out_1,
              plus the file stem only if a folder holds several XMLs; N is 1-based like MEME's motif_N;
              with --first-only only motif 1 is written, matching motif_num=0)
Header: >seqname|motif=motif_1|pos=123|strand=plus|p=1.2e-8
"""
import argparse
import sys
import xml.etree.ElementTree as ET
from pathlib import Path


def label_for(xml_path):
    """Folder name if it holds a single XML (e.g. meme_out_1); otherwise folder_stem."""
    p = Path(xml_path).resolve()
    if len(list(p.parent.glob("*.xml"))) == 1:
        return p.parent.name
    return f"{p.parent.name}_{p.stem}"


def convert(xml_path, out_dir, first_only=False, seen=None):
    seen = set() if seen is None else seen
    root = ET.parse(xml_path).getroot()

    # training sequence id -> human-readable name
    names = {s.get("id"): s.get("name", s.get("id"))
             for s in root.iter("sequence") if s.get("id")}

    written = []
    for idx, motif in enumerate(root.iter("motif"), start=1):
        if first_only and idx > 1:
            break
        lines = []
        for site in motif.iter("contributing_site"):
            seq = "".join(
                lr.get("letter_id", "?").replace("letter_", "")
                for lr in site.find("site").iter("letter_ref")
            )
            sid = site.get("sequence_id")
            header = (f">{names.get(sid, sid)}|motif={motif.get('id', idx)}"
                      f"|pos={site.get('position')}|strand={site.get('strand')}"
                      f"|p={site.get('pvalue')}")
            lines += [header, seq]
        if not lines:
            continue
        out = Path(out_dir) / f"{label_for(xml_path)}_motif{idx}.fas"
        if out in seen:
            raise SystemExit(f"Output name collision: {out.name} "
                             f"(rename the folders or files so labels are unique)")
        seen.add(out)
        out.write_text("\n".join(lines) + "\n")
        written.append((out, len(lines) // 2, len(seq)))
    return written


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("-o", "--out-dir", required=True)
    ap.add_argument("--first-only", action="store_true",
                    help="only motif 1 per file (matches drippy motif_num=0)")
    a = ap.parse_args()

    Path(a.out_dir).mkdir(parents=True, exist_ok=True)
    files = []
    for p in map(Path, a.inputs):
        files += sorted(p.rglob("*.xml")) if p.is_dir() else [p]

    seen = set()
    for f in files:
        try:
            for out, n, w in convert(f, a.out_dir, a.first_only, seen):
                print(f"{f.name} -> {out.name}: {n} sites, width {w}")
        except ET.ParseError as e:
            print(f"SKIP {f.name}: not valid XML ({e})", file=sys.stderr)


if __name__ == "__main__":
    main()
