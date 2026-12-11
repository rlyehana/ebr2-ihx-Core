"""③ 덮개 누설을 분리하고 Z-pipe의 열손실과 S4 보조 EM 펌프 양정을 적용한다."""

from components.ihx.ihx import rho_na
from components.pump.pump import PrimaryPumps
from components.zpipe.zpipe import Z_IN_M, Z_OUT_M, ZPipe
from ports import G, cli, port


class HotLeg:
    number = 3

    def __init__(self, c):
        self.c = c
        self.p = PrimaryPumps(c.boundary)
        self.z = ZPipe(parts_per_region=2)
        self.z.T_ambient_K = c.pool
        self.old = c.z

    def path(self, m, t, dt):
        h = self.z.hydraulics(m)
        # Z-pipe 도면 출구와 IHX 활성부 최상단의 31 mm 단차도 포함한다.
        buoy = (
            G * self.c.rho0 * (Z_OUT_M - Z_IN_M)
            - h["dp_grav_Pa"]
            + G * (self.c.rho0 - rho_na(self.z.Tf[-1])) * (4.939 - Z_OUT_M)
        )
        inertia = h["L_over_A_m_inv"] * (m - self.old) / dt if dt else 0.0
        em = self.p.em_dp_Pa(self.c.bc_time(t))
        return h["dp_loss_Pa"] + inertia - buoy - em, h["dp_loss_Pa"], buoy, inertia, em

    def step(self, r, dt):
        c = self.c
        t, T = r["time_s"], r["T_K"]
        m = r["mdot_kg_s"] * c.z_ratio
        if dt:
            dp, loss, buoy, I, em = self.path(m, t, dt)
            out = self.z.step(dt, T, m, t)
        else:
            out = self.z.init_steady(T, m, t)
            dp, loss, buoy, I, em = self.path(m, t, dt)
        self.old = m
        return port(
            c,
            t,
            3,
            out,
            m,
            r["p_star_Pa"] - dp,
            T_in_K=T,
            mdot_in_kg_s=r["mdot_kg_s"],
            leak_kg_s=r["mdot_kg_s"] - m,
            em_A=self.p.em_current_A(c.bc_time(t)),
            em_head_Pa=em,
            z_loss_Pa=loss,
            z_buoy_Pa=buoy,
            z_inertia_Pa=I,
            Q_to_pool_W=self.z.Q_to_pool_W,
            energy_error_W=self.z.last_energy_residual_W,
        )


if __name__ == "__main__":
    cli(HotLeg)
