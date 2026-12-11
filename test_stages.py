"""경계 전달, 수력 평형, 열수지와 데이터 구분을 확인한다. 실험 일치도 시험은 아니다."""

import itertools
import tempfile
import unittest
from pathlib import Path

from ports import CASES, NAMES, ROOT, Case, process, props, read, save
from stage2_reactor import channels, thermal_core
from stage3_em_zpipe import HotLeg
from tools.prepare_pressure import prepare


class Contract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = {}
        for test in CASES:
            cls.data[test] = [
                [
                    {k: float(v) for k, v in r.items() if k != "test"}
                    for r in read(ROOT / "results" / test / (n + ".csv"))
                ]
                for n in NAMES[1:]
            ]

    def test_fixed_pool_and_props(self):
        for test, stages in self.data.items():
            pool = Case(test).pool
            for j, s in enumerate(stages):
                self.assertEqual(len(s), 1801)
                for k, row in enumerate(s):
                    self.assertEqual(row["time_s"], k / 2)
                    self.assertEqual(row["stage"], j + 1)
                    self.assertEqual(row["pool_K"], pool)
                    if j == 0:
                        self.assertEqual(row["T_K"], pool)
                    for key, val in props(row["T_K"]).items():
                        self.assertAlmostEqual(row[key], val, places=9)
            self.assertNotEqual(stages[3][-1]["T_K"], pool)

    def test_csv_handoff_and_mass(self):
        for rows in self.data.values():
            for rr in zip(*rows, strict=True):
                for a, b in itertools.pairwise(rr):
                    self.assertEqual(a["T_K"], b["T_in_K"])
                    self.assertEqual(a["mdot_kg_s"], b["mdot_in_kg_s"])
                self.assertAlmostEqual(
                    rr[0]["p1_mdot_kg_s"] + rr[0]["p2_mdot_kg_s"],
                    rr[-1]["mdot_kg_s"] + sum(q["leak_kg_s"] for q in rr),
                    places=9,
                )
                self.assertAlmostEqual(
                    rr[1]["mdot_kg_s"],
                    rr[1]["core_hp_kg_s"]
                    + rr[1]["core_lp_kg_s"]
                    + rr[1]["bypass_kg_s"],
                    places=9,
                )

    def test_em_single_pressure_rise(self):
        for test, stages in self.data.items():
            for b, z in zip(stages[1], stages[2]):
                if test != "SHRT45R":
                    self.assertEqual(z["em_A"], 0.0)
                else:
                    self.assertGreater(z["em_A"], 0.0)
                self.assertAlmostEqual(
                    z["em_head_Pa"], 1720 * z["em_A"] / 9000, places=7
                )
                self.assertAlmostEqual(
                    z["p_star_Pa"],
                    b["p_star_Pa"]
                    + z["em_head_Pa"]
                    + z["z_buoy_Pa"]
                    - z["z_loss_Pa"]
                    - z["z_inertia_Pa"],
                    places=7,
                )

    def test_pressure_and_component_energy(self):
        for rows in self.data.values():
            for stage, key in (
                (0, "branch_error_Pa"),
                (1, "merge_error_Pa"),
                (3, "p_star_Pa"),
                (2, "energy_error_W"),
                (3, "energy_error_W"),
            ):
                self.assertLess(max(abs(r[key]) for r in rows[stage]), 1e-4)
            for q in rows[3]:
                self.assertEqual(int(q["low_Pe"]), int(q["Pe_shell_min"] < 30))

    def test_power_sum(self):
        for test, stages in self.data.items():
            zones, shares, axial = channels(Case(test).boundary)
            self.assertEqual([z.number for z in zones], [127, 510])
            self.assertAlmostEqual(sum(shares), 1.0)
            self.assertAlmostEqual(sum(axial), 1.0)
            rows = read(ROOT / "results" / test / "02_reactor_nodes.csv")
            for time in {float(r["time_s"]) for r in rows}:
                group = [r for r in rows if float(r["time_s"]) == time]
                self.assertEqual(len(group), 24)
                self.assertAlmostEqual(
                    sum(float(r["source_W"]) for r in group),
                    stages[1][round(2 * time)]["power_W"],
                    places=5,
                )

    def test_core_cell_balance(self):
        f, s = thermal_core([645.0], [700.0], 620.0, 20.0, 3e6, 0.2, 0.8, [1.0], 0.5)
        cp = props(645.0)["cp_J_kgK"]
        store = (850 * 0.369 * 0.2 * cp * (f[0] - 645) + 3e6 * 0.8 * (s[0] - 700)) / 0.5
        self.assertAlmostEqual(store + 20 * cp * (f[0] - 620), 3e6, places=5)

    def test_pressure_seed(self):
        for test in self.data:
            source = read(ROOT / "inputs" / f"pressure_{test}.csv")
            for k, row in enumerate(prepare(test, end_s=1)):
                for key in ("p_hp_Pa", "p_lp_Pa"):
                    self.assertAlmostEqual(row[key], float(source[k][key]), places=5)

    def test_normal_held_operating_point(self):
        new = self.data["NORMAL"]
        for j, stage in enumerate(new):
            for key in ("T_K", "p_star_Pa", "mdot_kg_s"):
                ref = self.data["SHRT17"][j][0][key]
                self.assertLess(max(abs(r[key] - ref) for r in stage), 1e-6)
        self.assertTrue(all(r["power_W"] == 57290000.0 for r in new[1]))
        self.assertTrue(
            all(r["p1_rpm"] == 799.03 and r["p2_rpm"] == 764.92 for r in new[0])
        )

    def test_loop_and_standalone_match(self):
        for test, stages in self.data.items():
            balances = read(ROOT / "results" / test / "pump_balance.csv")
            self.assertEqual(len(balances), 4 * len({r["time_s"] for r in balances}))
            for r in balances:
                a = stages[0][round(float(r["time_s"]) * 2)]
                path = r["path"].lower()
                self.assertAlmostEqual(
                    a[path + r["pump"] + "_kg_s"], float(r["branch_kg_s"]), places=7
                )
                self.assertAlmostEqual(
                    a["p_" + path + "_Pa"],
                    sum(float(r["net" + str(j) + "_Pa"]) for j in (2, 3, 4)),
                    places=5,
                )
                self.assertLess(abs(float(r["residual_Pa"])), 1e-5)
                self.assertAlmostEqual(
                    float(r["pump_net_Pa"])
                    + float(r["em_Pa"])
                    + float(r["buoy_total_Pa"]),
                    float(r["flow_loss_Pa"]) + float(r["inertia_total_Pa"]),
                    places=5,
                )
            for q in read(ROOT / "results" / test / "pump_equilibrium.csv"):
                self.assertLess(float(q["max_abs_Pa"]), 1e-5)
                self.assertAlmostEqual(
                    float(q["transient_lower_kg_s"]),
                    stages[0][round(float(q["time_s"]) * 2)]["mdot_kg_s"],
                    places=6,
                )

    def test_coastdown_and_low_flow_sign(self):
        for test in ("SHRT17", "SHRT45R"):
            last = self.data[test][0][-1]
            for key in ("p1", "p2"):
                self.assertEqual(last[key + "_rpm"], 0.0)
                self.assertGreater(last[key + "_mdot_kg_s"], 0.0)
                self.assertAlmostEqual(
                    last[key + "_head_Pa"],
                    -358530 * 0.0471 * last[key + "_mdot_kg_s"] / 250.2,
                    places=7,
                )
        trace = read(ROOT / "results/SHRT17/pump_newton.csv")
        trace = [row for row in trace if float(row["time_s"]) == 51]
        self.assertGreater(float(trace[0]["max_abs_Pa"]), 100.0)
        self.assertLess(float(trace[-1]["max_abs_Pa"]), 2e-7)

    def test_reject_wrong_stage_or_test(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "input.csv"
            rows = read(ROOT / "results/SHRT17/02_reactor.csv")[:2]
            for field, bad in (
                ("stage", 1),
                ("test", "SHRT45R"),
                ("time_s", 0.0),
                ("T_K", 385.0),
            ):
                item = rows[1].copy()
                item[field] = bad
                save(path, [rows[0], item])
                c = Case("SHRT17")
                with self.assertRaises(ValueError):
                    process(HotLeg(c), c, path, Path(tmp) / "out.csv")


if __name__ == "__main__":
    unittest.main()
