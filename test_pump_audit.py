"""검증 자료의 출처 구분, 비교 시각 및 압력수지 일관성을 검사한다."""

import math
import unittest
from statistics import mean

from ports import read
from tools.pump_audit import CASES, OUT, arc226, figures, start, team


class PumpAudit(unittest.TestCase):
    def test_regimes(self):
        for q in (0.0, 0.1, 6.08, 15.011, 15.012, 15.013, 233.0, -3.0):
            for s in (0.0, 0.55 * q / 250.2 * 870, 20.0, 799.03):
                if s >= 0:
                    self.assertAlmostEqual(arc226(s, q), team.pump_head(s, q), places=6)
        for row in read(OUT / "equation.csv"):
            self.assertEqual(int(row["N"]), 1801)
            self.assertLess(float(row["max_orig_error_Pa"]), 1e-6)
            self.assertLess(float(row["max_rebuild_error_Pa"]), 1e-6)

    def test_separate_taps(self):
        data = read(OUT / "initial.csv")
        v = [float(r["tap_error_Pa"]) for r in data if r["test"] == "SHRT17"]
        self.assertAlmostEqual(sum(v), 0.0, places=5)
        for row in data:
            if row["test"] == "SHRT45R" and row["pump"] == "2":
                self.assertFalse(row["ANL_discharge_Pa"])
        *_, source = start("SHRT45R", "source45")
        self.assertAlmostEqual(source[0]["tap_error_Pa"], 0.0, places=6)
        self.assertAlmostEqual(
            source[0]["upper_model_Pa"], source[0]["upper_ANL_Pa"], places=6
        )

    def test_paired_data(self):
        for case in CASES:
            data = figures(case)
            self.assertEqual([v["time_s"] for v in data], list(range(901)))
            if case == "SHRT45R":
                self.assertEqual(
                    [v["time_s"] for v in data if v["zpipe_in_K"] is None],
                    list(range(70, 201)),
                )
            pairs = read(OUT / (case + "_paired.csv"))
            for k, r in enumerate(pairs):
                self.assertEqual(int(r["time_s"]), k)
                self.assertAlmostEqual(
                    float(r["sum2_figure"]), data[k]["hp2_kg_s"] + data[k]["lp2_kg_s"]
                )
            for v in read(OUT / "scores.csv"):
                if v["mode"] != "baseline" or v["test"] != case:
                    continue
                vals = pairs[int(v["start_s"]) : int(v["end_s"]) + 1]
                k = v["signal"]
                err = [
                    float(r[k + "_model"]) - float(r[k + "_figure"])
                    for r in vals
                    if r[k + "_figure"]
                ]
                self.assertEqual(len(err), int(v["N"]))
                self.assertAlmostEqual(mean(err), float(v["bias"]))
                self.assertAlmostEqual(
                    math.sqrt(mean(e * e for e in err)), float(v["RMSE"])
                )

    def test_pressure_parts(self):
        for case in CASES:
            fractions = {}
            for row in read(OUT / (case + "_rotor.csv")):
                rotor = float(row["rotor_Pa"])
                other = float(row["other_Pa"])
                self.assertAlmostEqual(
                    rotor + other + float(row["inertia_Pa"]),
                    float(row["buoy_Pa"]) + float(row["EM_Pa"]),
                    places=5,
                )
                self.assertAlmostEqual(
                    100 * rotor / (rotor + other), float(row["fraction_pct"])
                )
                if row["pump"] == "1" and float(row["time_s"]) == 900:
                    fractions[row["path"]] = float(row["fraction_pct"])
            self.assertNotEqual(fractions["HP"], fractions["LP"])


if __name__ == "__main__":
    unittest.main()
