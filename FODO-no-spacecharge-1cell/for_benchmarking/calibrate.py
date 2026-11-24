"""Calibrate finite-particle tracking bands using the evaluator's statistics checks."""
from pathlib import Path
import re
import numpy as np
from scipy.stats import binomtest
from analytic import ROOT, optics
from fodo_analysis import read_opal_stat
from reference_calibration import campaign, change, digest, load
from evaluator import checks, fodo
from evaluator.cli import DEFAULT_REFERENCE

PARTICLE_COUNT = 10000
SEEDS = {"fit": range(1101, 1120), "holdout": range(2101, 2111), "control": [3101]}


def cases():
    template = (ROOT / "inputs/fodo.in").read_text()
    count_pattern = r"\bREAL\s+n_particles\s*=\s*(\d+)\s*;"
    if re.findall(count_pattern, template) != [str(PARTICLE_COUNT)]:
        raise ValueError(f"Expected the reference deck to use {PARTICLE_COUNT} particles")
    result = {}
    for group, seeds in SEEDS.items():
        deck = template
        if group == "control":
            deck = change(deck, "        corr_x,", "        -corr_x,")
        for seed in seeds:
            result[case_name(group, seed)] = f"OPTION, SEED={seed};\n" + deck
    return result


def case_name(group, seed):
    return f"n{PARTICLE_COUNT}-{group}-{seed}"


def metrics(path, ref, count):
    header = path.read_text().split("&data", 1)[0]
    for name in ("s", "rms_x", "rms_y", "numParticles", "emit_x", "emit_y"):
        unit = "1" if name == "numParticles" else "m"
        blocks = [s for s in re.findall(r"&column\s+(.*?)&end", header, re.S)
                  if re.search(rf"\bname={name},", s)]
        if (len(blocks) != 1 or f"units={unit}," not in blocks[0] or
                (name.startswith("emit_") and "normalized emittance" not in blocks[0].lower())):
            raise ValueError(f"Unexpected SDDS column or unit for {name}")
    raw = read_opal_stat(path)
    table = {k: raw[k] for k in ("s", "rms_x", "rms_y", "numParticles")}
    for p in "xy":
        table["emit_n" + p] = raw["emit_" + p]
    if not all(np.isfinite(v).all() for v in table.values()) or not np.all(np.diff(table["s"]) > 0):
        raise ValueError(f"Nonfinite or unordered history in {path}")
    if not np.all(table["numParticles"] == count):
        raise ValueError(f"Unexpected population in {path}")
    checks = fodo.envelope(table, ref) + fodo.emittance(table, ref, "statistics")
    values = {c["check"]: c["absolute_error"] if c["unit"] == "%" else
              100*c["absolute_error"]/c["reference"] for c in checks}
    return {"sha256": digest(path), "metrics_pct": values,
            "envelope_pct": max(values[n] for n in values if not n.startswith("peak_")),
            "emittance_pct": max(values[n] for n in values if n.startswith("peak_"))}


def analyze(batch):
    precise = load(DEFAULT_REFERENCE)
    vague_path = DEFAULT_REFERENCE.with_name("fodo-vague.json")
    vague = load(vague_path)
    if vague["shared_optics_sha256"] != digest(DEFAULT_REFERENCE):
        raise ValueError("Vague profile requires different shared optics")
    np.testing.assert_allclose(precise["curve_s_sigma_x_sigma_y_m"],
                               optics()["curve_s_sigma_x_sigma_y_m"], rtol=1e-12, atol=1e-15)
    groups = {
        group: {
            seed: metrics(batch / case_name(group, seed) / "execution/case.stat", precise, PARTICLE_COUNT)
            for seed in seeds
        }
        for group, seeds in SEEDS.items()
    }
    nominal = list(groups["fit"].values()) + list(groups["holdout"].values())
    if len({tuple(row["metrics_pct"].values()) for row in nominal}) != len(nominal):
        raise ValueError(f"Repeated identical tracking metrics across nominal seeds at N={PARTICLE_COUNT}")
    bands = {
        key: max(row[key] for row in groups["fit"].values())
        for key in ("envelope_pct", "emittance_pct")
    }
    held = list(groups["holdout"].values())
    passes = sum(within_limits(row, bands) for row in held)
    control_rejected = all(not within_limits(row, bands) for row in groups["control"].values())
    provisional = {
        "envelope_pct": precise["envelope_tolerance_pct"],
        "emittance_pct": precise["emittance_tolerance_pct"],
    }
    interval = binomtest(passes, len(held)).proportion_ci(confidence_level=.95)
    return {
        "passed": control_rejected and passes == len(held),
        "profiles_sha256": [digest(DEFAULT_REFERENCE), digest(vague_path)],
        "scorer_sha256": digest(Path(fodo.__file__)),
        "populations": {PARTICLE_COUNT: {
            "cases": groups,
            "candidate_upper_limits_pct": bands,
            "provisional_thresholds_pct": provisional,
            "provisional_joint_holdout_passes": sum(within_limits(row, provisional) for row in held),
            "joint_holdout_passes": passes,
            "holdout_total": len(held),
            "joint_holdout_95pct_exact_interval": list(interval),
            "control_rejected": control_rejected,
        }},
    }


def within_limits(row, limits):
    return all(row[key] <= limit for key, limit in limits.items())


if __name__ == "__main__":
    campaign(ROOT, cases, analyze, (Path(fodo.__file__), Path(checks.__file__), DEFAULT_REFERENCE,
                                    DEFAULT_REFERENCE.with_name("fodo-vague.json")))
