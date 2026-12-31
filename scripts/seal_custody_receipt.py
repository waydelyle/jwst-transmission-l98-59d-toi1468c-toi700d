#!/usr/bin/env python3
"""
Seal CUSTODY_RECEIPT.json for jwst-transmission-l98-59d-toi1468c-toi700d.
Hashes EVERY regular file on disk (excluding CUSTODY_RECEIPT.json, SHA256SUMS,
BLACKBOARD.md, SCOREBOARD.json, __pycache__, .git, .DS_Store) AND binds all
10 pruned raw STScI MAST Level-3 FITS entries and any omitted bulk .npz cubes
from both parent custody manifests.

Zero Python assert statements; zero U+2013/U+2014 dashes.
"""

import datetime
import hashlib
import json
import os
import sys
from pathlib import Path

WS = Path(__file__).resolve().parent.parent
UNSEALED_SKIP = {"CUSTODY_RECEIPT.json", "SHA256SUMS", "BLACKBOARD.md", "SCOREBOARD.json", ".DS_Store"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    m1 = json.loads((WS / "ROUND_0/parent_custody_manifest.json").read_text(encoding="utf-8"))
    m2 = json.loads((WS / "ROUND_0/parent_wasp39b_soss_custody.json").read_text(encoding="utf-8"))

    pruned_raw: dict[str, dict] = {}
    unshipped_cubes: dict[str, dict] = {}
    for entry in m1["files"]:
        if entry.get("status") == "pruned_after_extraction":
            pruned_raw[entry["relative_path"]] = {
                "sha256": entry["sha256"],
                "size_bytes": entry["size_bytes"],
                "mast_uri": entry["mast_uri"],
                "derived_product": entry["derived_product"],
            }
        elif entry.get("status") == "present":
            rel = entry["relative_path"]
            if not (WS / rel).is_file():
                unshipped_cubes[rel] = {
                    "sha256": entry["sha256"],
                    "size_bytes": entry["size_bytes"],
                    "obs_id": entry.get("obs_id", ""),
                }

    pruned_raw[f"data/tmp_raw/{m2['obs_id']}_x1dints.fits"] = {
        "sha256": m2["raw_sha256"],
        "size_bytes": m2["raw_bytes"],
        "mast_uri": m2["mast_uri"],
        "derived_product": m2["cube_path"],
    }
    if not (WS / m2["cube_path"]).is_file():
        unshipped_cubes[m2["cube_path"]] = {
            "sha256": m2["cube_sha256"],
            "size_bytes": m2["cube_bytes"],
            "obs_id": m2["obs_id"],
        }

    sealed_files: dict[str, dict] = {}
    total_bytes = 0
    for root, dirs, files in os.walk(WS):
        dirs[:] = [d for d in dirs if d not in (".venv", "__pycache__", ".git")]
        for fn in sorted(files):
            if fn in UNSEALED_SKIP:
                continue
            fp = Path(root) / fn
            if fp.is_symlink():
                continue
            rel = fp.relative_to(WS).as_posix()
            sz = fp.stat().st_size
            total_bytes += sz
            sealed_files[rel] = {
                "sha256": sha256_file(fp),
                "size_bytes": sz,
            }

    receipt = {
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "project_id": "jwst-transmission-l98-59d-toi1468c-toi700d",
        "release_version": "v1.0.0",
        "n_sealed_files": len(sealed_files),
        "sealed_total_bytes": total_bytes,
        "n_pruned_raw_fits": len(pruned_raw),
        "pruned_raw_total_bytes": sum(v["size_bytes"] for v in pruned_raw.values()),
        "n_unshipped_extracted_cubes": len(unshipped_cubes),
        "unshipped_cubes_total_bytes": sum(v["size_bytes"] for v in unshipped_cubes.values()),
        "historical_verifier_digests": {
            "round0_initial_seal": "e05243e98a0ad4756c8129f2f998c9eda056cb54f8a9aa21864fea328f29ace9",
            "post_round2_ch4_cls_amendment": "6660bc3fdc0c9408d76dca04e9f314a7fd021b4235065706f28e2a3656d8e97f",
            "public_release_v1_0_0": sealed_files.get("verifier/verify_lab03.py", {}).get("sha256"),
        },
        "files": sealed_files,
        "pruned_raw_fits": pruned_raw,
        "unshipped_extracted_cubes": unshipped_cubes,
    }
    out_p = WS / "CUSTODY_RECEIPT.json"
    out_p.write_text(json.dumps(receipt, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    rec_sha = sha256_file(out_p)
    print(f"Sealed {len(sealed_files)} files + {len(pruned_raw)} pruned raw FITS + {len(unshipped_cubes)} unshipped cubes into {out_p}")
    print(f"CUSTODY_RECEIPT.json SHA-256: {rec_sha}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
