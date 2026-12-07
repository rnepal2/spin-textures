"""Generate the small read-only research-page dataset from the archived runs."""
import json
from pathlib import Path

RESEARCH = Path(__file__).resolve().parent
WEB = RESEARCH.parents[1] / "frontend/src/data/fieldGate.json"


def main():
    data = json.loads((RESEARCH / "results/field-continuation.json").read_text())
    standard = [row for row in data["grid_runs"]
                if row["coarse_step_T"] == .5 and row["seed_offset"] != 0]
    assert [row["size"] for row in standard] == [64, 128, 256]
    assert all(row["status"] == "bracketed_relaxation_outcomes" for row in standard)
    assert all(row["bracket_T"] == standard[0]["bracket_T"] for row in standard)
    result = {"sizes": [row["size"] for row in standard], "bounds_T": standard[0]["bracket_T"]}
    pulses = json.loads((RESEARCH / "results/field-pulses.json").read_text())
    rows = [r for r in pulses["runs"] if r["pulse_field_T"] == 8]
    assert len(rows) == 3 and len({r["timestep_ps"] for r in rows}) == 3
    assert all(r["classification"] == "lost" for r in rows)
    assert all(r["charge_jump_bracket_ps"] == rows[0]["charge_jump_bracket_ps"] for r in rows)
    result["pulse"] = {
        "initial_T": pulses["initial_field_T"],
        "target_T": rows[0]["pulse_field_T"],
        "loss_interval_ps": rows[0]["charge_jump_bracket_ps"][0],
    }
    WEB.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
