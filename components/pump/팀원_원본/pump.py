"""
pump.py - EBR-II primary pumps (#1, #2) and auxiliary EM pump.
Version for NORMAL (steady) operation: speed and current are constants.
For SHRT-17 / SHRT-45R, the same functions are called with s(t), I(t) from CSV.

Source: ANL-ARC-226 Rev.1, Eq. 3.1-3.7 and Table 3.1.4.1.2
(numbers taken from the team document, Tables 4-5).
Units: SI everywhere, pump speed in rpm.

[팀원 원본] 펌프 담당 팀원이 PDF(펌프/pump.pdf)로 준 코드를 글자 그대로 옮겼다.
고치지 않는다. 계통에서는 components/pump/pump.py가 이 파일의 함수를 가져다 쓴다.
(BC_DIR "bc" 폴더는 저장소에서는 경계조건_CSV/ 이다. 감싸는 파일이 직접 읽는다.)
"""
import math

# ---------- Main pumps: rated values (one pump) ----------
S_R = 870.0          # rated speed [rpm]
W_R = 250.2          # rated mass flow [kg/s]
H_R = 358_530.0      # rated head [Pa] (do NOT use 37.7 m - inconsistent)
TORQUE_R = 1300.0    # rated torque [N*m]

# ---------- Head-curve coefficients (Eq. 3.1, 3.5-3.6) ----------
B1, B2 = 1.1740, 0.0818
B3M, B3T, B3L = -0.2558, -0.5923, -0.0471   # pump / stopped-turbulent / stopped-laminar
B4T, B4L = 1.9, 1.0
EPS_M = 0.55         # pump vs stopped-rotor boundary
W_T = 0.06           # turbulent vs laminar boundary (in w/W_R)


def pump_head(s_rpm, w):
    """Pressure rise of ONE main pump [Pa].
    s_rpm : pump speed [rpm]
    w     : mass flow through this pump [kg/s] (negative = reverse flow)
    """
    s = max(s_rpm, 0.0) / S_R   # small negative rpm in data is noise -> 0
    wb = w / W_R
    # pick b3, b4 by operating regime
    if s > EPS_M * wb:              # rotor turning, pump pushes sodium
        b3, b4 = B3M, B4T
    elif wb >= W_T:                 # rotor ~stopped, fast (turbulent) flow
        b3, b4 = B3T, B4T
    else:                           # rotor ~stopped, slow (laminar) flow
        b3, b4 = B3L, B4L
    sign = 1.0 if wb >= 0 else -1.0
    h_bar = B1 * s**2 + B2 * s * wb + b3 * sign * abs(wb)**b4
    return h_bar * H_R


def speed_for(w, dp, s_max=1.5 * S_R):
    """Inverse: which speed [rpm] gives head dp [Pa] at flow w [kg/s].
    Bisection; useful to find the normal-operation speed."""
    lo, hi = 0.0, s_max
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if pump_head(mid, w) < dp:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def pump_power(s_rpm, w, rho):
    """Power of ONE main pump [W].
    Returns (hydraulic power, shaft power estimate).
    Shaft power uses rated torque scaled as s^3 (affinity law) -
    reliable only near rated speed. Shaft power ends up as heat in sodium
    (motor is in a sealed enclosure above the sodium, its losses go to air)."""
    p_hyd = w * pump_head(s_rpm, w) / rho
    omega_r = 2 * math.pi * S_R / 60
    p_shaft = TORQUE_R * omega_r * (max(s_rpm, 0.0) / S_R)**3
    return p_hyd, p_shaft


# ---------- Auxiliary EM pump (on the Z-pipe) ----------
EM_DP0 = 1720.0      # [Pa] ~0.25 psi at 500 gpm (900 F)
EM_I0 = 9000.0       # [A] current at the rating point (ANL-ARC-226 p.30, 1.4 V rectifier)
EM_N = 1             # dp ~ I^n, n ~ 1 fitted from ANL-ARC-226 Fig. 3.2.4.1.5 (Q ~ I^0.47, dp ~ Q^2)


def em_pump_dp(current=EM_I0, n=EM_N):
    """Pressure rise of the EM pump [Pa]. Goes to the Z-pipe branch.
    current = 0 -> pump off -> 0 Pa."""
    if current <= 0:
        return 0.0
    return EM_DP0 * (current / EM_I0)**n


# ---------- Boundary conditions from CSV (ANL-ARC-226 tables) ----------
# bc_pump_speed_SHRT17.csv       <- Table 3.1.4.1.1, p.14
# bc_pump_speed_SHRT45R.csv      <- Table 3.2.4.1.1, p.29
# bc_em_pump_current_SHRT45R.csv <- Table 3.2.4.1.2, p.31
import csv, os, bisect  # noqa: E401,E402

BC_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bc")
_cache = {}


def _load(name, cols):
    if name not in _cache:
        with open(os.path.join(BC_DIR, name), encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        _cache[name] = [[float(r[c]) for r in rows] for c in cols]
    return _cache[name]


def _interp(t, ts, ys):
    """Linear interpolation; holds the first/last value outside the table."""
    if t <= ts[0]:
        return ys[0]
    if t >= ts[-1]:
        return ys[-1]
    i = bisect.bisect_right(ts, t)
    t0, t1, y0, y1 = ts[i-1], ts[i], ys[i-1], ys[i]
    return y0 + (y1 - y0) * (t - t0) / (t1 - t0)


def pump_speed(t, test, pump_id):
    """Pump speed [rpm] at time t [s].
    test: 'normal', 'SHRT17' or 'SHRT45R'; pump_id: 1 or 2.
    'normal' = steady state at t = 0 of SHRT-45R (60 MW, ~99% rated flow).
    Negative rpm in the data (~-1 rpm, SHRT-45R late) is noise -> 0."""
    if test == "normal":
        t = 0.0
        test = "SHRT45R"
    ts, s1, s2 = _load(f"bc_pump_speed_{test}.csv",
                       ["time_s", "pump1_rpm", "pump2_rpm"])
    s = _interp(t, ts, s1 if pump_id == 1 else s2)
    return max(s, 0.0)


def em_current(t, test):
    """EM pump current [A] at time t [s]. Off (0 A) in SHRT-17."""
    if test == "SHRT17":
        return 0.0
    if test == "normal":
        t = 0.0
    ts, cur = _load("bc_em_pump_current_SHRT45R.csv", ["time_s", "current_A"])
    return _interp(t, ts, cur)


def pump_outputs(t, test, w1, w2):
    """Everything the pump part gives to the loop at time t.
    w1, w2: mass flow through pump #1 and #2 [kg/s] (from the loop equation).
    Returns dict of pressures [Pa]."""
    return {
        "dp_pump1": pump_head(pump_speed(t, test, 1), w1),
        "dp_pump2": pump_head(pump_speed(t, test, 2), w2),
        "dp_em": em_pump_dp(em_current(t, test)),
    }


# ---------- Checks ----------
if __name__ == "__main__":
    print("0) Speeds at t=0 from CSV vs speed needed by the model:")
    for test, w, dp in [("SHRT45R", 240.5, 288.5e3), ("SHRT17", 233.2, 299.9e3)]:
        print(f"   {test}: CSV {pump_speed(0, test, 1):.1f} rpm, "
              f"model needs {speed_for(w, dp):.1f} rpm")
    print("   EM current: SHRT45R t=0 "
          f"{em_current(0, 'SHRT45R'):.0f} A, t=700 s {em_current(700, 'SHRT45R'):.0f} A")
    out = pump_outputs(0, "SHRT45R", 240.5, 240.2)
    print("   outputs at t=0 SHRT45R:", {k: round(v) for k, v in out.items()})

    print("1) Rated point (870 rpm, 250.2 kg/s):")
    print(f"   head = {pump_head(S_R, W_R):,.0f} Pa   (must be 358,530)")

    print("2) Measured normal operating point (SHRT-45R t=0, pump #1):")
    w1, dp1 = 240.5, 288.5e3
    s1 = speed_for(w1, dp1)
    print(f"   {w1} kg/s and {dp1/1e3} kPa need {s1:.0f} rpm (~800 rpm on the speed plot)")

    print("3) Normal operation at nominal loop flow 485 kg/s (242.5 per pump):")
    # DEMO ONLY: loop resistance from the measured point, dp = R*w^2.
    # The real loop pressure drop comes from the loop-momentum code.
    R = dp1 / w1**2
    w_n = 485.0 / 2
    s_n = speed_for(w_n, R * w_n**2)
    print(f"   loop R = {R:.3f} Pa/(kg/s)^2 -> speed needed {s_n:.0f} rpm, "
          f"head {pump_head(s_n, w_n)/1e3:.1f} kPa")

    print("4) Power at the normal point (rho ~ 860 kg/m3 at ~370 C):")
    p_hyd, p_shaft = pump_power(s1, w1, 860.0)
    print(f"   hydraulic {p_hyd/1e3:.0f} kW, shaft ~{p_shaft/1e3:.0f} kW per pump "
          f"-> ~{2*p_shaft/1e3:.0f} kW of heat into the cold pool")

    print("5) Pump regimes at 0 rpm, 125 kg/s (stopped rotor = resistance):")
    print(f"   head = {pump_head(0, 125.1)/1e3:.1f} kPa (negative = brakes the flow)")

    print("6) EM pump at reference current:")
    print(f"   dp = {em_pump_dp():.0f} Pa")
