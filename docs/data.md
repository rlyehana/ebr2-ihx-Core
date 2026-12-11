# 파일을 열 때 확인할 내용

[처음으로](../README.md) · [구간별 식](model.md)

## 경계 파일의 공통 열

기본 위치는 `results/SHRT17` 또는 `results/SHRT45R`이다. CSV는 Excel과 Python에서 읽을 수 있도록 UTF-8 BOM을 쓴다. 한 행은 한 시각의 출구 상태다. `ports.csv`는 대표 시각 13개를 네 경계씩 묶은 요약이다.

|열|단위|해석|
|---|---|---|
|`test`, `stage`, `time_s`|이름, 번호, s|시험 구분, 1~4단계, 펌프 정지 절차 시작 이후 시간|
|`pool_K`|K|고정 외부 소듐 온도|
|`T_K`, `T_C`|K, °C|다음 구간에 넘기는 온도와 섭씨 환산|
|`mdot_kg_s`|kg/s|누설 등을 분리한 뒤의 출구 질량유량|
|`p_star_Pa`|Pa|풀 정수압을 뺀 환산압. 1단계는 두 경로의 표시용 가중값이며 계산에는 각 압력을 사용|
|`rho_kg_m3`|kg/m³|밀도|
|`cp_J_kgK`|J/(kg·K)|정압비열|
|`mu_Pa_s`|Pa·s|점성계수. README 표의 mPa·s는 이 값의 1,000배|
|`k_W_mK`|W/(m·K)|열전도도|
|`leak_kg_s`|kg/s|해당 단계에서 풀 쪽으로 빠진 유량. 노심 우회 후 재합류분은 제외|

온도와 유량, 환산압을 전달하며 네 소듐 물성은 [같은 온도식](../components/ihx/ihx.py)에서 계산한다. 다음 단계는 강제로 다른 물성을 끼워 넣은 입력을 거부한다. 현재 식은 압력에 따른 물성 변화를 모델링하지 않는다. 2~4단계의 `T_in_K`와 `mdot_in_kg_s`는 이전 단계의 출구값을 그대로 남긴다.

## 구성품별로 볼 열

|파일|열|확인할 내용|
|---|---|---|
|01_pumps.csv|`p1_in_K`, `p1_out_K`, `p1_mdot_kg_s`, `p1_rpm`, `p1_head_Pa`|1번 펌프 입출구 온도, 유량, 회전수와 순양정. 2번은 p2로 시작|
|01_pumps.csv|`hp1_kg_s`, `lp1_kg_s`, `hp2_kg_s`, `lp2_kg_s`|개별 관 유량. 음수는 모델상 역류|
|01_pumps.csv|`p_hp_Pa`, `p_lp_Pa`, `hp_kg_s`, `lp_kg_s`|2단계로 전달하는 두 입구 압력과 합산 유량|
|02_reactor.csv|`lower_hp_K`, `lower_lp_K`, `core_hp_K`, `core_lp_K`|하부 혼합 온도와 각 영역 비가열 구간을 지난 출구 온도|
|02_reactor.csv|`core_mix_K`, `upper_in_K`, `upper_A_K`, `T_K`|우회 전 합산, 우회 합류, 상부 A, 상부 B의 순서|
|02_reactor_nodes.csv|`source_W`, `Na_K`, `effective_solid_K`|대표 9개 시각의 HP·LP 각 12칸 출력과 온도|
|03_em_zpipe.csv|`em_A`, `em_head_Pa`, `Q_to_pool_W`|보조 전류, EM 압력 상승, 풀로 전달한 열률|
|04_ihx.csv|`secondary_in_K`, `secondary_out_K`, `secondary_kg_s`|2차측 입출구 온도와 유량|
|04_ihx.csv|`Q_1_wall_W`, `Q_wall_2_W`, `Pe_shell_min`, `low_Pe`|1차→벽, 벽→2차 열률, 최소 페클레 수, 30 미만이면 1|
|04_ihx.csv|`return_minus_pool_K`|풀 귀환 온도에서 고정 풀 온도를 뺀 값|

`branch_error_Pa`는 1·2번 펌프가 공통 HP·LP 입구에 도달할 때의 최대 압력차다. `merge_error_Pa`는 2단계 HP와 LP의 상부 도달 압력 차이다. `energy_error_W`는 해당 구성품의 이산 열수지 잔차다. 값이 작아도 모델이 실험을 정확하게 예측한다는 보장은 없다.

## 입력과 근거

- [팀원 원본의 기준 커밋](https://github.com/SHARPY6854/ebr2-ihx/tree/e5a079e618e1a77f060053c5839f148effa2d740)에서 펌프, 하부·상부 플레넘, Z-pipe, IHX 및 필요한 경계표를 선별했다. 원래의 임시 노심, 통합 실행기와 외부 풀 시간적분 코드는 사용하지 않았다. IHX의 활성부 출구 높이에 선택 인자 하나를 추가했다.
- [ANL-ARC-226 Rev.1 벤치마크](https://publications.anl.gov/anlpubs/2012/06/73647.pdf) 식 3.1~3.7, 3장 경계표, 5장 초기 유량을 바탕으로 한 [팀원 입력 CSV](../경계조건_CSV)와 기존 SHRT-17 초기값을 쓴다. `bc_power_SHRT45R.csv`는 팀원이 ANL/NSE-22/11 그림 5.10에서 정리한 총출력 경계다. 공간 발열률 계측자료가 아니다.
- [ANL/NSE-22/11 Rev.2](https://publications.anl.gov/anlpubs/2023/04/181948.pdf)의 표 4.1~4.9에 기반한 수력 치수와 표 4.10~4.11 및 4.14~4.15의 35군 요약을 사용했다. [129C](../inputs/129C.csv)는 SHRT-17, [138B](../inputs/138B.csv)는 SHRT-45R이다. 전자는 PDF 125~126쪽, 후자는 135~136쪽에 있다. 보조 EM 펌프 운전 구분은 PDF 58·65쪽에 나온다.
- [초기 등가 발열률](../inputs/qvol_cell_proxy.csv)은 기존 신연료 2D2G 형상으로 만든 계산 자료다. 두 시험 각각 35군 × 12개 높이를 담았다. `qcell_proxy_W_m3`는 셀 전체 기준이며 연료 금속 부피 기준 발열률과 구분한다.
- [17 압력표](../inputs/pressure_SHRT17.csv)와 [45R 압력표](../inputs/pressure_SHRT45R.csv)는 이 브랜치의 [압력 계산 도구](../tools/prepare_pressure.py)에서 산출했다. 센서에서 수집한 시계열이 아니다. 결과 파일은 모두 모델 계산값이다.

## 검토할 때 남길 정보

시험명, 단계 번호, 파일 이름과 열, 시각, 예상한 값과 단위를 적으면 해당 식까지 추적할 수 있다. 예를 들어 `SHRT17 / 02 / core_mix_K / 120 s`와 `SHRT17 / 02 / T_K / 120 s`는 측정 위치가 다른 계산량이다. 외부 공유 전에는 팀 코드의 이용 범위와 데이터 배포 조건을 따로 확인한다.
