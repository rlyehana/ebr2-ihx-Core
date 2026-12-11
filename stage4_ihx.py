"""④ IHX 1차·벽·2차를 풀어 외부 풀로 돌아가는 1차 소듐의 상태를 출력한다."""

from components.ihx.ihx import cp_na, friction_factor_darcy, k_na, mu_na, rho_na
from components.ihx.ihx_component import IHXComponent
from components.zpipe.zpipe import FLOW_AREA_M2
from ports import G, cli, port


class Exchanger:
    number = 4

    def __init__(self, c):
        self.c = c
        self.hx = IHXComponent(c.boundary, n_nodes=80, outlet_elev_m=2.302)
        self.old = c.hx
        self.rest = 0.0

    def path(self, m, dt):
        hx = self.hx.model
        h = self.hx.hydraulics(m)
        T = hx.T1[-1]
        re = m * 0.025 / (0.642 * mu_na(T))
        outlet = (
            m
            * m
            / (2 * rho_na(T) * 0.642**2)
            * (1 + 0.173 / 0.025 * friction_factor_darcy(re))
        )
        expansion = (
            m
            * m
            / (2 * rho_na(hx.T1[0]) * FLOW_AREA_M2**2)
            * (1 - FLOW_AREA_M2 / hx.A1) ** 2
        )
        loss = h["dp_loss_Pa"] + outlet + expansion + self.rest * (m / self.c.hx) ** 2
        buoy = G * self.c.rho0 * h["dz_m"] - h["dp_grav_Pa"]
        inertia = (
            (h["L_over_A_m_inv"] + 0.173 / 0.642) * (m - self.old) / dt if dt else 0.0
        )
        return loss - buoy + inertia, loss, buoy, inertia

    def step(self, r, dt):
        c = self.c
        t, T = r["time_s"], r["T_K"]
        m = r["mdot_kg_s"] * c.hx_ratio
        if dt:
            dp, loss, buoy, I = self.path(m, dt)
            out = self.hx.step(dt, T, m, c.bc_time(t))
        else:
            out = self.hx.init_steady(T, m, c.bc_time(t))
            self.rest = (r["p_star_Pa"] - self.path(m, 0)[0]) / (m / c.hx) ** 2
            dp, loss, buoy, I = self.path(m, 0)
        self.old = m
        hx = self.hx.model
        sec, ms = self.hx.secondary_bc(c.bc_time(t))
        pe = min(m * hx.Dh1 / hx.A1 * cp_na(v) / k_na(v) for v in hx.T1)
        v = self.hx.last
        return port(
            c,
            t,
            4,
            out,
            m,
            r["p_star_Pa"] - dp,
            T_in_K=T,
            mdot_in_kg_s=r["mdot_kg_s"],
            leak_kg_s=r["mdot_kg_s"] - m,
            ihx_loss_Pa=loss,
            ihx_buoy_Pa=buoy,
            ihx_inertia_Pa=I,
            secondary_in_K=sec,
            secondary_out_K=v["T2_out_K"],
            secondary_kg_s=ms,
            Q_1_wall_W=v["Q_1toW_W"],
            Q_wall_2_W=v["Q_Wto2_W"],
            Pe_shell_min=pe,
            low_Pe=int(pe < 30),
            energy_error_W=v["energy_residual_W"],
            return_minus_pool_K=out - c.pool,
        )


if __name__ == "__main__":
    cli(Exchanger)
