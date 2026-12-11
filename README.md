# ebr2-ihx-Core

**주펌프 검토** · [초기 압력 보정과 회전자 저항 분석 PDF](output/pdf/EBR-II_pump_pressure_audit.pdf) · [실험 오차표와 재실행 방법](review/pumps/README.md)

SHRT-17의 55.15%는 900초 고압 유로 한 경로에서 계산한 손실 비율이다. 직접 계측된 펌프별 차압 비율은 확인되지 않았다. 기존 기준 계산은 유지하고 원문 입력을 대조한 결과를 별도로 기록했다.

**① 펌프부터 검토하려면 [회전수에서 네 분기 유량을 구하는 과정](docs/pumps.md)을 먼저 읽으면 된다.** 51초의 실제 반복값과 900초의 구동력·저항을 대입해 설명한다.

[정상운전 기준](results/NORMAL/README.md) · [세 조건의 펌프 그래프](docs/pump_flow.svg) · [유량 결정 코드](tools/prepare_pressure.py)

EBR-II의 노심을 포함한 1차 소듐 계통을 **네 개의 독립 실행 파일**로 나눴다. 외부 풀은 시험별로 온도를 고정한다. 각 단계의 출구를 CSV로 저장하므로 한 구성품만 고쳐서 다시 계산할 수 있다.

[SHRT-17 물성표와 그래프](results/SHRT17/README.md) · [SHRT-45R 물성표와 그래프](results/SHRT45R/README.md) · [계산식과 가정](docs/model.md) · [CSV 열과 출처](docs/data.md)

```mermaid
flowchart TB
    P["외부 소듐 풀 · 온도 고정"] --> A1["① 주펌프 1"]
    P --> A2["① 주펌프 2"]
    A1 --> H["② 하부 HP → 고압 노심 12칸"]
    A2 --> H
    A1 --> L["② 하부 LP → 외곽 노심 12칸"]
    A2 --> L
    H --> M["우회 합류 → 상부 A → 상부 B"]
    L --> M
    M --> Z["③ Z-pipe 18칸 · S4에서 EM 양정"]
    Z --> X["④ IHX 80칸 · 1차 / 벽 / 2차"]
    X --> R["풀 귀환 온도 기록"]
    R -. "풀 온도 고정" .-> P
```

## 어느 파일부터 열면 되는가

|순서|실행 파일|입력|출력|
|---|---|---|---|
|①|[stage1_pumps.py](stage1_pumps.py)|고정 풀 온도, 주펌프 회전수, 계산된 HP·LP 배압|[01_pumps.csv](results/SHRT17/01_pumps.csv) 두 펌프와 입구관별 유량·압력|
|②|[stage2_reactor.py](stage2_reactor.py)|①, 시험별 출력표, 35군과 12개 높이|[02_reactor.csv](results/SHRT17/02_reactor.csv) 하부·노심·상부 온도와 [노드별 값](results/SHRT17/02_reactor_nodes.csv)|
|③|[stage3_em_zpipe.py](stage3_em_zpipe.py)|②, EM 전류, 외부 풀 온도|[03_em_zpipe.csv](results/SHRT17/03_em_zpipe.csv) 압력 상승, 관 열손실과 출구 물성|
|④|[stage4_ihx.py](stage4_ihx.py)|③, IHX 2차측 입구 온도와 유량|[04_ihx.csv](results/SHRT17/04_ihx.csv) 1차 귀환 물성, 2차 출구와 열수지|

표의 CSV 링크는 SHRT-17 예시다. SHRT-45R도 [같은 구조](results/SHRT45R)다. 팀원의 펌프·플레넘·Z-pipe·IHX를 사용하며, **노심은 기존 자체 해석의 2영역 × 12축방향 노드 열저장 모델**을 적용했다. 팀원의 임시 노심과 단일 통합 실행기, 변온 풀 모델은 포함하지 않았다.

## 실행

저장소 루트에서 Python 3.10 이상을 사용한다. 표준 라이브러리만 필요하다. 기본 시험은 SHRT-17이다. 같은 출력 이름을 다시 사용하면 기존 CSV가 갱신된다.

```powershell
python stage1_pumps.py
python stage2_reactor.py
python stage3_em_zpipe.py
python stage4_ihx.py
```

저장된 ②의 결과를 그대로 쓰고 **③만 따로 검토**하려면 아래 한 줄로 충분하다. 기본 결과를 보존하려면 별도 출력 경로를 준다.

```powershell
python stage3_em_zpipe.py --test SHRT45R --input results/SHRT45R/02_reactor.csv --output scratch/my_zpipe.csv
```

④도 이 새 파일로 돌리려면 다음처럼 입력을 지정한다.

```powershell
python stage4_ihx.py --test SHRT45R --input scratch/my_zpipe.csv --output scratch/my_ihx.csv
```

펌프 회전수만으로 계통 유량을 정할 수 없어 **하부 입구의 계산 압력표**를 동봉했다. 하류 저항, 발열, EM 전류 등 유량에 영향을 주는 조건을 바꿔 전체 유량을 다시 결정할 때만 `python -m tools.prepare_pressure --test SHRT17`을 실행한 뒤 해당 시험 네 단계를 순서대로 실행한다. 이 도구는 네 구성품의 시간별 수력 피드백을 사용해 압력표를 갱신한다. 평소 개별 실행에서는 다른 단계의 계산기를 호출하지 않는다.

정상 기준은 SHRT-17의 0초 경계조건과 회전수를 유지한다. 각 실행 파일의 `--test`에 `NORMAL`, `SHRT17`, `SHRT45R` 중 하나를 지정한다. 예를 들어 다음 두 명령은 서로 다른 계산을 한다.

```powershell
# 전체 유로의 부력과 저항으로 운전점을 구하고 압력표를 저장한다.
python -m tools.prepare_pressure --test NORMAL
# 방금 저장한 압력표를 읽어 펌프 입구관 유량을 다시 푼다.
python stage1_pumps.py --test NORMAL
```

대표 시각 표와 그림은 `python -m tools.summary`로 갱신한다. `python -m unittest -v`는 입력 구분, 네 경계의 물성 전달, 질량수지, 압력, EM 적용 횟수, 열수지와 노드 출력을 점검한다.

## 900초 계산값

|경계|SHRT-17 온도 K|유량 kg/s|SHRT-45R 온도 K|유량 kg/s|
|---|---:|---:|---:|---:|
|① 하부 플레넘 입구|624.71|12.145|616.93|28.814|
|② 상부 플레넘 출구|674.16|11.896|690.34|28.223|
|③ Z-pipe 출구|657.89|11.810|676.39|28.019|
|④ IHX 1차 출구|565.59|11.785|559.33|27.960|

![SHRT-17 네 경계의 온도와 상부 출구 유량](results/SHRT17/trend.svg)

- ②의 노심 출구와 상부 플레넘 출구는 위치가 다르다. SHRT-17의 120초는 각각 707.32 K와 687.63 K다. `core_mix_K`와 `T_K`를 구분한다.
- SHRT-17은 EM 전원이 차단된다. SHRT-45R은 900초에 약 1,766 Pa의 EM 양정이 더해진다. 두 시험의 출력과 다른 경계조건도 다르므로 유량 차이 전체를 EM 효과로 해석할 수 없다.
- ④와 ①의 온도차는 고정 풀 경계에서 유지된다. 모든 수치는 계산값이다. 저유량에서 IHX의 상관식 적용 범위를 벗어나는 시점은 `low_Pe` 열에 표시했다. 검증된 안전 예측에 사용하지 않는다.
