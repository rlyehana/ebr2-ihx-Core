# 주펌프 압력 보정과 정지 저항 검증

[10쪽 분석 PDF](../../output/pdf/EBR-II_pump_pressure_audit.pdf) · [네 단계 압력수지 해설](../../docs/pumps.md) · [기준 구현](../../stage1_pumps.py)

**55.15%는 SHRT-17의 900초 HP 한 경로에 대한 모델값이다.** 양정과 부력, 현재 경로의 등가 관성·마찰을 수지로 대조했다. 이를 실험으로 측정한 펌프의 고유 저항 비율이나 펌프 두 대의 손실 합으로 해석할 수 없다.

## 읽는 순서

1. [초기점](initial.csv)에서 `raw_pump_Pa`는 원식의 압력 상승이고 `raw_discharge_Pa`는 흡입 손실을 뺀 값이다. 현 코드의 토출압은 `model_discharge_Pa`다. SHRT-17의 목표 양정은 두 토출압 평균 42.4 psi에 추정 흡입 손실을 더한 값이다. 1번 실측 토출압은 42.9 psi이고 2번은 41.9 psi다. 평균을 맞춘 뒤에도 각 토출압은 실측과 약 3.45 kPa씩 차이가 난다.
2. [보정 제거 진단](no_offset.csv)은 같은 초기 온도와 미상 손실에서 양정 보정만 제거하고 네 분기 유량을 다시 푼 결과다. 지정한 초기 유량과 두 양정 곡선을 그대로 동시에 만족할 수 있는지 검사한다. 독립 실험이나 새로운 운전 시나리오가 아니다.
3. [원식 구현](equation.csv)은 식 3.1~3.7과 `pump_head`를 같은 rpm·유량으로 대조한다. `max_blend_Pa`는 전환부 보간 차이, `max_abs_adjustment_Pa`는 초기 양정 보정의 최댓값이다. `max_stop_clamp_Pa`는 음수 회전수를 0으로 제한한 팀원 입력과 비교하여 SHRT-17에서 추가로 정지 시각을 지정한 효과만 기록한다.
4. [17 손실](SHRT17_rotor.csv)과 [45R 손실](SHRT45R_rotor.csv)은 1초별로 두 펌프와 두 관을 나눴다. `fraction_pct = 100 × rotor_Pa / (rotor_Pa + other_Pa)`다. 관성과 부력, EM은 분모에서 제외한다. 저항은 압력 손실의 크기로 양수를 썼다. 45R의 실제 잠김 여부를 확정하는 값은 아니다.
5. [17 대조표](SHRT17_paired.csv), [45R 대조표](SHRT45R_paired.csv), [통계](scores.csv)를 함께 읽는다. `figure`는 실험 점선 판독값, `model`은 기준 계산, `error`는 계산 − 판독이다. `sum2`는 펌프 2의 HP와 LP 관 합이다. `hot`은 17의 보조 노심 출구와 계산 혼합 출구, 45R의 Z-pipe 입구와 계산 상부 B 출구를 비교한다. 17은 집합체별 가중 방식이 알려지지 않아 정량 검증에 제약이 있다.

## 세 가지 교차검사

|검사|계산 내용|해석 범위|
|---|---|---|
|[시간간격](time_check.csv)|같은 조건에서 0.5초와 0.25초 적분을 1초 시각에 대조|시간 이산화 변화의 크기만 판단|
|[분기별 요구 저항](frozen_check.csv)|계산 870초 온도장, 관성 0, 840~899초 실험 유량 평균을 두 펌프에 대칭 적용|두 관의 차이를 공통 저항 하나로 설명할 수 있는지 진단|
|[압력 반영 B](pressure45_calculated.csv)와 [압력·분배 반영 C](source45_calculated.csv)|45R의 1번 토출 41.84 psi, 2번 동압 가정, 상부 6.51 psi를 적용하고 C에 표 3.5 분배비도 적용|두 계산 모두 시각 0의 미상 손실을 기준 절차로 다시 산정했다. 과도 유량·온도를 정합 목표로 사용하지 않았다.|

기준 계산 A는 커밋 `cc4ba87`에 둔 입력과 모델을 유지했다. `scores.csv`의 `mode`가 A는 `baseline`, B는 `pressure45`, C는 `source45`다. 120~899초에 SHRT-45R의 LP 평균차율은 각각 +53.38%, +52.04%, +65.87%다. 원문 초기 압력과 분배를 적용해도 상당한 차이가 남는다.

## 데이터 이력과 한계

- [ANL-ARC-226 Rev.1](https://publications.anl.gov/anlpubs/2012/06/73647.pdf#page=31)의 11·26쪽 초기압, 식 3.1~3.7 및 표 3.1.4.1.2를 사용했다. 표의 37.7 m와 식 3.7j의 358,530 Pa를 맞추기 위해 임의로 밀도를 바꾸지 않았다.
- [ANL/NSE-22/11 Rev.2](https://publications.anl.gov/anlpubs/2023/04/181948.pdf#page=52)의 2.3절에서 작동한 유량계를 확인했다. [17 판독값](SHRT17_figures.csv)은 그림 5.1·5.4, [45R 판독값](SHRT45R_figures.csv)은 그림 5.18·5.20의 점선이다. 확대도 5.3·5.19와 유량을 교차검사했다. 45R은 그림의 실제 단절과 본문의 결측 설명을 감안해 70~200초의 Z-pipe 온도를 비웠다. 판독 해상도는 센서 정확도를 뜻하지 않는다.
- [ANL 후속 모델 4.7.3절](https://publications.anl.gov/anlpubs/2023/04/181948.pdf#page=152) 및 [NURETH-16 논문 7쪽](https://glc.ans.org/nureth-16/data/papers/13060.pdf#page=7)은 두 시험의 잠김 상태를 다르게 둔 배경을 설명한다. [SAS4A/SASSYS-1 펌프 모델](https://sas-doc.nse.anl.gov/5.7.1/Part02/Ch05/hydra-pump.html)의 잠김 손실계수를 NATDEMO의 유량항 계수로 바로 치환할 수 없다.
- 정상 기준은 17의 시각 0을 유지하는 자체 검산이다. 별도 정상운전 실험으로 집계하지 않았다. 이 폴더의 실험 대조는 공개 그림에서 산출했으며 원시 계측, ETTD 내부 자료나 보고서 원본을 포함하지 않는다.

## 재실행

저장소 루트에서 실행한다. 앞의 두 분석 및 단위 검사는 표준 Python 3.10 이상으로 동작한다. PDF 제작은 ReportLab과 Windows의 맑은 고딕, Segoe UI를 쓴다. PDF는 이번 검토판의 본문과 수치를 포함하므로 모델을 바꾸면 해설과 표의 고정 수치도 갱신해야 한다.

```powershell
python -m tools.pump_audit
python -m tools.pump_crosscheck
python -m unittest -v
python -m tools.pump_report
```

판독 CSV를 다시 만들 경우에만 pdfplumber와 ANL/NSE-22/11 Rev.2 원문이 필요하다. 원문을 준비한 다음 실제 위치를 인자로 넘긴다.

```powershell
python -m tools.pump_figure_data "경로/ANL_NSE_22_11_Rev2.pdf"
```
