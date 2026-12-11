"""IHX를 계통 공통 규약(init_steady / step / hydraulics)에 맞춰 감싼 연결용 파일.

ihx.py 본체는 고치지 않는다. 2차측(중간 루프) 경계조건은 사양서 CSV에서 IHX가 직접 읽는다.
"""

from typing import Dict, Optional

from components.ihx import ihx as ihx_model


class IHXComponent:
    name = "IHX"
    status = "완료: 80층 대향류 모델, SHRT-17 정상상태 -0.2 %"

    def __init__(self, test: str = "SHRT17", secondary_flow_scale: Optional[float] = None, **model_kwargs) -> None:
        """secondary_flow_scale: 2차측 유량표 배율. 기본은 SHRT-45R만 5474.5/5079.5
        (유량표 0초 값이 초기조건 표와 7 % 어긋남, 07_SHRT45R_초기유량_판정.md의 권장안)."""
        if secondary_flow_scale is None:
            secondary_flow_scale = ihx_model.SHRT45R_FLOW_SCALE if test == "SHRT45R" else 1.0
        self.model = ihx_model.create_ihx(**model_kwargs)
        self.secondary_bc = ihx_model.load_secondary_bc(test, flow_scale=secondary_flow_scale)
        self.last: Dict[str, object] = {}

    def init_steady(self, T_in_K: float, mdot_kg_s: float, t_s: float = 0.0) -> float:
        T2_in, m2 = self.secondary_bc(t_s)
        self.last = ihx_model.solve_ihx_steady(self.model, T_in_K, mdot_kg_s, T2_in, m2)
        return float(self.last["T1_out_K"])

    def step(self, dt_s: float, T_in_K: float, mdot_kg_s: float, t_s: float) -> float:
        T2_in, m2 = self.secondary_bc(t_s)
        self.last = ihx_model.step_ihx(self.model, dt_s, T_in_K, mdot_kg_s, T2_in, m2)
        return float(self.last["T1_out_K"])

    def hydraulics(self, mdot_kg_s: float) -> Dict[str, float]:
        """ihx.py의 dp_grav는 크기(+)라서, 계통 규약(유동 방향 높이 변화 dz와 같은 부호)으로 바꾼다.
        1차측은 4.939 m에서 2.372 m로 내려가므로 dz < 0, dp_grav < 0."""
        h = dict(self.model.hydraulics(mdot_kg_s))
        dz = self.model.z_bot - self.model.z_top
        h["dz_m"] = dz
        h["dp_grav_Pa"] = -abs(h["dp_grav_Pa"]) if dz < 0 else abs(h["dp_grav_Pa"])
        return h
