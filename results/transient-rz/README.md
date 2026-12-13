# SHRT 사고 중 발열과 온도

[입력·수식·실행 방법](../../docs/transient-rz.md) · [추가 분석 PDF](../../output/pdf/EBR-II_Transient_RZ_Sensitivity.pdf)

0~900초에서 소듐 밀도에 따른 R–Z 2군 기본모드를 단계마다 풀고, 총출력 시간표를 각 위치에 배분한 신연료 근사 민감도 계산이다.

| 시험 | 전체 연료 중심 추정 최고 | 위치 | 전체 벌크 소듐 최고 | 그림 및 애니메이션 |
|---|---:|---|---:|---|
| SHRT-17 | 923.04 K, 102.0 s | Partial 그룹 25, z = 32.29 cm | 921.43 K, 105.0 s | [그림](SHRT17/overview.png) · [GIF](SHRT17/transient.gif) |
| SHRT-45R | 978.98 K, 40.5 s | Driver 그룹 32, z = 35.36 cm | 966.51 K, 79.5 s | [그림](SHRT45R/overview.png) · [GIF](SHRT45R/transient.gif) |

기본 시간 간격은 0.5초다. 전체 연료 중심 추정 최고는 0~200초의 0.125초 검사에서 SHRT-17 **929.71 K, 103.0초**, SHRT-45R **979.21 K, 40.375초**였다. SHRT-17의 최고점은 시간 간격을 줄였을 때 약 6.7 K 높아졌다. 이 계산의 국부 피크에는 시간 이산화 영향이 남는다. [시간 간격과 잔차 대조](verification.csv)

소듐 벌크 최고는 NIST의 1기압 정상 비점 1156.09 K 아래에 있었다. 모델의 U-5Fs 연료 중심 추정은 IAEA 비교 보고서가 언급한 고상선 하한 1200 K 아래에 있었다. 이 차이는 참고 온도와의 비교다. 실제 국부 비등, 피복 손상 및 최고 핀의 안전 판정에는 별도 근거가 필요하다. [NIST](https://nvlpubs.nist.gov/nistpubs/TechnicalNotes/NIST.TN.2273.pdf#page=41) · [IAEA 비교 보고서](https://www-pub.iaea.org/MTCD/Publications/PDF/TE-1819_web.pdf#page=69)

## 파일 읽기

| 자료 | SHRT-17 | SHRT-45R |
|---|---|---|
| 매 시간 단계의 최고온도·위치 | [CSV](SHRT17/hotspot_history.csv) | [CSV](SHRT45R/hotspot_history.csv) |
| 피크 요약 | [CSV](SHRT17/peak_summary.csv) | [CSV](SHRT45R/peak_summary.csv) |
| R–Z 수치 이력 | [CSV](SHRT17/rz_history.csv) | [CSV](SHRT45R/rz_history.csv) |
| 중성자속 상대 형상·체적 발열 스냅숏 | [NPZ](SHRT17/rz_frames.npz) | [NPZ](SHRT45R/rz_frames.npz) |
| 연료봉과 냉각재 온도 스냅숏 | [압축 CSV](SHRT17/temperature_frames.csv.gz) | [압축 CSV](SHRT45R/temperature_frames.csv.gz) |
| 계통 시간 이력·선택 위치 온도 | [계통 이력](SHRT17/history.csv) · [노드](SHRT17/node_temperatures.csv) | [계통 이력](SHRT45R/history.csv) · [노드](SHRT45R/node_temperatures.csv) |
| 실험 곡선 대조와 오차 통계 | [시각별 대조](SHRT17/paired.csv) · [통계](SHRT17/metrics.csv) | [시각별 대조](SHRT45R/paired.csv) · [통계](SHRT45R/metrics.csv) |

NPZ에서 두 군의 상대 중성자속 배열은 시각, 에너지군, 반경, 높이 순이다. 체적 발열 배열은 시각, 반경, 높이 순이며 단위는 W/m³다. 연료봉 CSV의 발열률은 연료 체적 기준이며, R–Z 체적 발열률은 균질화 셀 기준이다. GIF의 열수력 패널은 연료가 있는 그룹의 가열부 축 셀을 보여준다. 정확한 높이와 온도 최대 시각은 피크 CSV에서 확인한다.
