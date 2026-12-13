# EBR-II 1차 소듐 계통 열수력 해석

EBR-II의 정상 운전, SHRT-17 및 SHRT-45R을 계산하고 공개 계측 곡선과 비교한 검토본이다. 정상 운전점과 두 과도 계산의 재현을 확인했으며, 저압 분기 유량과 일부 온도 피크의 실험 검증은 남아 있다.

**[최종 보고서 PDF](output/pdf/EBR-II_Thermal_Hydraulics_Final.pdf)** · **[계통 연동 계산 코드](analysis/run.py)** · **[계산 결과와 실험 비교](results/coupled/README.md)** · **[모델과 수식](docs/analysis-guide.md)**

**[사고 중 R–Z 2군·국부 온도 추가 분석](docs/transient-rz.md)** · **[두 시험의 애니메이션과 CSV](results/transient-rz/README.md)** · **[추가 분석 PDF](output/pdf/EBR-II_Transient_RZ_Sensitivity.pdf)**

## 1. 노형과 계산할 시험

EBR-II는 풀형 소듐냉각 고속로다. 주펌프 두 대의 고압·저압 분기가 노심 안쪽과 외곽을 별도로 공급한다. 냉각재는 상부 플레넘에서 섞여 Z-pipe와 중간열교환기(IHX)를 거쳐 외부 풀로 돌아온다.

| 조건 | 모델에서 재현한 상황 |
|---|---|
| 정상 | SHRT-17의 초기 회전수·출력·입구 조건 유지 |
| SHRT-17 | 1차·중간계통 펌프 전원 상실, 원자로 정지, 보조 EM 펌프 꺼짐 |
| SHRT-45R | 1차·중간계통 펌프 전원 상실, 제어봉 자동 삽입 억제, 보조 EM 펌프 배터리 운전 |

## 2. 네 단계와 코드

~~~mermaid
flowchart LR
    P["고정 온도 소듐 풀"] --> A["① 주펌프 1·2<br/>각각 HP·LP로 분기"]
    A --> B["② HP·LP 하부 플레넘 → 35개 등가 노심 채널 → 상부 플레넘"]
    B --> C["③ Z-pipe와 보조 EM 펌프"]
    C --> D["④ IHX 1차·벽·2차"]
    D --> P
~~~

| 단계 | 무엇을 계산하는가 | 현재 연동 모델의 코드 |
|---|---|---|
| ① 펌프·분기 | 회전수와 펌프 곡선으로 양정을 구하고 관로·밸브 손실과 함께 분기 압력을 계산 | [펌프](stage1_pumps.py), [밸브·역류](analysis/pumps.py) |
| ② 플레넘·노심 | 채널 공통 차압과 유량합을 풀고, 발열부·비발열부의 열저장과 연료봉의 네 온도를 계산 | [채널 유량·열 연동](analysis/channel_flow.py), [노심·연료봉](analysis/core.py) |
| ③ EM·Z-pipe | 전류에 따른 EM 양정, 소듐과 관 벽의 열교환, 외부 풀 열손실 계산 | [Z-pipe](stage3_em_zpipe.py), [벽 전도](analysis/heat_structures.py) |
| ④ IHX | 1차 소듐·벽·2차 소듐의 온도와 1차 귀환 유량 계산 | [IHX 연결](stage4_ihx.py), [열교환기](components/ihx/ihx.py) |

전체 유량은 네 단계의 압력수지로 정한다. 구성품 모델과 CSV 인터페이스는 각각 유지한다. 한 단계만 따로 검토할 때는 아래의 기존 독립 실행 자료를 참고한다.

## 3. 실행과 결과

저장소 루트에서 Python 3.10 이상으로 실행한다. 추가 패키지는 계산에 필요하지 않다.

~~~powershell
python -B -m analysis --case all
~~~

- 정상 120초, SHRT-17과 SHRT-45R 각 900초를 계산한다.
- `scratch/coupled`에 유량·온도 이력, 선택 시각의 노드 온도, 실험 대조표가 생긴다.
- 빠른 실행 확인은 `python -B -m analysis --case SHRT17 --until 2`로 할 수 있다. 기존 결과와 분리하려면 `--output scratch/smoke`를 붙인다.
- [계산과 실험의 비교표·그래프](results/coupled/README.md)에 기본 실행의 결과를 정리했다.

## 4. 실험 대조에서 확인한 범위

정상 운전점은 유지됐다. SHRT-17에서 2번 저압관의 유동 방향이 실험 곡선과 달랐다. SHRT-45R에서 2번 저압관 평균 유량은 2.120 kg/s였고 실험 판독 평균은 1.265 kg/s였다. 계측 위치, 온도 결측, 모델 경계조건은 [검증 결과](results/coupled/README.md)에 정리했다.

## 기존 독립 실행과 검토 이력

- [기존 네 단계 독립 실행 모델의 설명](docs/model.md) · [단계별 CSV 규격](docs/data.md) · [펌프 개별 실행](docs/pumps.md)
- [기존 정상운전 결과](results/NORMAL/README.md) · [기존 SHRT-17 결과](results/SHRT17/README.md) · [기존 SHRT-45R 결과](results/SHRT45R/README.md)
- [주펌프 보정 검토](review/pumps/README.md) · [펌프 검토 PDF](output/pdf/EBR-II_pump_pressure_audit.pdf)

기존 단계별 CSV는 초기 2영역 계통 모델의 이력이다. 최신 35채널 결과는 `results/coupled`에 있다.
