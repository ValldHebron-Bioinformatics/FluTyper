#!/usr/bin/env python3
"""Read the HA cleavage site motif from a sample's HA protein and call the pathotype from it.

This is a reading of the sequence, not a nearest-reference label. FluTyper's GetCDS and
TranslateToProtein already map each sample's HA onto the protocol's reference CDS and split it
into HA1 and HA2, so the cleavage site is exactly the junction between the two: the motif is
the C-terminal residues of HA1, and HA2 begins with the conserved GLF of the fusion peptide.

The call follows the WOAH/EFSA criterion, which is defined for H5 and H7 ONLY: multiple basic
residues at the cleavage site make a virus highly pathogenic. Any other HA reads
'not applicable' - a monobasic H13 is not "LPAI" in the WOAH sense, it is simply outside the
framework. The subtype is taken from <results_dir>/inferred_subtypes.csv when it is there; with
no subtype to check, the motif is read and the call is made as before, because an absent file
must not silently turn every sample into 'not applicable'. In practice, for an H5:

  HPAI   >= 3 basic residues (K or R) in P1-P5 (a furin consensus R-X-K/R-R at P4-P1 always
         satisfies that count, so it is noted in the reason but never decides the call)
         e.g. ...SPLREKRRKR / GLF   (clade 2.3.4.4b)
  LPAI   a monobasic site, i.e. a basic P1 without that polybasic stretch
         e.g. ...LRNVPQRETR / GLF

Anything that cannot be read is 'indeterminate' and never LPAI: no HA1, no conserved GLF
anchor at the start of HA2, an unresolved residue (X) or a gap inside the motif, an HA1 too
short to hold one, or a P1 that is not basic (which means the junction is not where the
alignment put it).

Trailing '*' and '-' are trimmed off the end of HA1 before the motif is read, so "a gap inside
the motif" above means one that survives that trim. See _clean_tail: on the unaligned
translation this script reads, a trailing gap does not occur.

Usage: ha_cleavage_site.py <results_dir> <out.csv>
       reads <results_dir>/samples/<id>/proteins/<id>_HA1_PROT.fasta (and _HA2_PROT.fasta),
       and <results_dir>/inferred_subtypes.csv for the subtype when present, then writes
       ID,inferred_subtype,cleavage_motif,pathotype_cleavage,basic_p1_p5,cleavage_reason
"""
import csv
import glob
import os
import re
import sys

BASIC = set("KR")
ANCHOR = "GLF"          # start of HA2, the fusion peptide
MOTIF_FLANK = 9         # HA1 residues reported before the junction
UNREADABLE = set("X-*?")
WOAH_SUBTYPES = ("H5", "H7")   # the only HAs the cleavage-site criterion is defined for
OUT_COLUMNS = ["ID", "inferred_subtype", "cleavage_motif", "pathotype_cleavage", "basic_p1_p5",
               "cleavage_reason"]


def _clean_tail(seq):
    """Trim the translation stop and any trailing gaps off the end of HA1.

    This reads the *unaligned* translation (see _one), which carries the sample's own residues
    and no alignment padding: in a screening of 1,390 samples not one motif contained a gap, so
    the '-' here never fires on that input and is only belt and braces.

    It matters if that ever changes. Were this pointed at the aligned proteins, every HA1 would
    end in padding, and trimming it would shift the P5-P1 window onto upstream residues and read
    a motif the sample does not cover - a confident HPAI or LPAI call off the wrong residues, on
    a notifiable-disease classification. Whoever repoints _one at the aligned branch must decide
    what to do with that padding first; dropping '-' from the rstrip below is enough to send a
    trailing gap down the "unreadable residue(s)" path instead, at the cost of turning every
    padded sample indeterminate.
    """
    return (seq or "").strip().upper().rstrip("*-")


def h_subtype(subtype):
    """The H of a subtype label ('H5N1', 'A / H5N1', 'H5Nx' -> 'H5'), or None if it has no H
    number ('HxNx', '', None): an undetermined H could still be an H5, so it is not gated out."""
    match = re.search(r"H(\d+)", str(subtype or "").upper())
    return f"H{int(match.group(1))}" if match else None


def read_cleavage(ha1_protein, ha2_protein, flank=MOTIF_FLANK, anchor=ANCHOR, subtype=None):
    """Motif and pathotype call at the HA1/HA2 junction. Never guesses: see module docstring."""
    result = {"motif": "", "call": "indeterminate", "basic_p1_p5": None, "reason": ""}

    ha1 = _clean_tail(ha1_protein)
    ha2 = (ha2_protein or "").strip().upper().lstrip("-")
    if not ha1:
        result["reason"] = "no HA1 protein"
        return result
    if not ha2.startswith(anchor):
        result["reason"] = f"HA2 does not start with the conserved {anchor} anchor"
        return result

    p1_p5 = ha1[-5:]
    if len(ha1) < 5:
        result["reason"] = f"HA1 is only {len(ha1)} residues: too short to read a cleavage site"
        return result

    result["motif"] = f"{ha1[-flank:]}/{ha2[:len(anchor)]}"

    # The WOAH/EFSA criterion is an H5/H7 rule. Reading a monobasic site on any other HA as
    # "LPAI" would report a pathotype the framework does not define for it. The motif above is
    # still reported, so the site stays auditable; only the call is withheld.
    h = h_subtype(subtype)
    if h is not None and h not in WOAH_SUBTYPES:
        result["call"] = "not applicable"
        result["reason"] = (f"the cleavage-site criterion is defined for "
                            f"{' and '.join(WOAH_SUBTYPES)} only, and this is {h}")
        return result

    bad = sorted(set(p1_p5) & UNREADABLE)
    if bad:
        result["reason"] = f"unreadable residue(s) {''.join(bad)} in the cleavage motif"
        return result

    basic = sum(1 for aa in p1_p5 if aa in BASIC)
    result["basic_p1_p5"] = basic
    if p1_p5[-1] not in BASIC:
        result["reason"] = f"P1 residue {p1_p5[-1]} is not basic: the HA1/HA2 junction does not look aligned"
        return result

    # R-X-K/R-R as written: R at P4, K or R at P2, R at P1. Any such site already has >= 3 basic
    # residues, so this only names the consensus in the reason; it never decides the call.
    p4, p2, p1 = p1_p5[-4], p1_p5[-2], p1_p5[-1]
    furin = p4 == "R" and p2 in BASIC and p1 == "R"
    if basic >= 3 or furin:
        result["call"] = "HPAI"
        result["reason"] = (f"{basic} basic residues in P1-P5"
                            + (" and a furin consensus R-X-K/R-R at P4-P1" if furin else ""))
    else:
        result["call"] = "LPAI"
        result["reason"] = f"monobasic cleavage site ({basic} basic residues in P1-P5)"
    return result


def _read_protein(path):
    if not path or not os.path.exists(path):
        return ""
    seq = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq)


def read_subtypes(results_dir):
    """{sample id: subtype} from <results_dir>/inferred_subtypes.csv (SubtypeDetection's table).

    Returns {} when the file is absent, so a results folder without it reads exactly as before
    rather than turning every sample into 'not applicable'."""
    path = os.path.join(results_dir, "inferred_subtypes.csv")
    if not os.path.exists(path):
        return {}
    out = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            keys = {(k or "").strip().lower(): (v or "").strip()
                    for k, v in row.items() if k is not None}
            sid = keys.get("sample_id") or keys.get("sampleid") or keys.get("id")
            subtype = keys.get("inferred_subtype") or keys.get("subtype")
            if sid:
                out[sid] = subtype or ""
    return out


def _one(sample_dir, subtypes=None):
    sid = os.path.basename(sample_dir.rstrip("/"))
    subtype = (subtypes or {}).get(sid, "")
    # Deliberately the unaligned proteins: TranslateToProtein emits these from the sample's own
    # CDS, while its aligned twins (<id>_<prot>_PROT_aligned.fasta, which this pattern does not
    # match) are padded against the reference. _clean_tail explains why that distinction decides
    # whether the cleavage site can be read at all.
    ha1 = glob.glob(os.path.join(sample_dir, "proteins", "*_HA1_PROT.fasta"))
    ha2 = glob.glob(os.path.join(sample_dir, "proteins", "*_HA2_PROT.fasta"))
    out = read_cleavage(_read_protein(ha1[0] if ha1 else ""),
                        _read_protein(ha2[0] if ha2 else ""), subtype=subtype)
    return {"ID": sid, "inferred_subtype": subtype,
            "cleavage_motif": out["motif"], "pathotype_cleavage": out["call"],
            "basic_p1_p5": "" if out["basic_p1_p5"] is None else out["basic_p1_p5"],
            "cleavage_reason": out["reason"]}


def main(results_dir, out_csv):
    sample_dirs = sorted(glob.glob(os.path.join(results_dir, "samples", "*")))
    sample_dirs = [d for d in sample_dirs if os.path.isdir(d)]
    if not sample_dirs:
        sys.exit(f"{results_dir}: no samples/ subdirectories found.")
    subtypes = read_subtypes(results_dir)
    rows = [_one(d, subtypes) for d in sample_dirs]
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=OUT_COLUMNS)
        w.writeheader()
        w.writerows(rows)
    counts = {}
    for r in rows:
        counts[r["pathotype_cleavage"]] = counts.get(r["pathotype_cleavage"], 0) + 1
    print(f"{len(rows)} samples -> {out_csv}")
    for call in ("HPAI", "LPAI", "indeterminate", "not applicable"):
        if call in counts:
            print(f"  {call}: {counts[call]}")
    return rows


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
