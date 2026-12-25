# SectionBEM

**한국어** | [English](README.en.md)

치수, 그림, DXF 도면만 있으면 임의 형상 단면의 비틀림상수 J와 단면적, 단면2차모멘트, 도심을 구한다.

- **코드를 짜지 않는다.** 꼭짓점 좌표와 필렛 반경을 TOML 파일에 적고 명령 한 줄로 계산한다.
- **말이나 그림으로도 된다.** Claude Code 스킬에 치수를 말하거나 단면 그림을 주면, 빠진 치수를 묻고 입력 작성부터 계산까지 한다.
- **DXF를 읽는다.** 낱개 선과 호로 그린 도면도 폐곡선으로 잇고, 한 도면의 여러 단면을 나눠 읽는다. 잇지 못하면 그 위치를 알려 준다.
- **입력 실수를 잡는다.** 선의 교차, 변에 들어가지 않는 필렛, 의심스러운 단위 등을 계산 전에 검사한다.
- **메시를 조절할 필요가 없다.** J를 경계요소법(BEM)으로 구해 단면 내부를 나누지 않는다.

![결과 예](examples/plate_with_holes.png)

> **주의 및 면책**
> - 전단중심, 뒴상수(Iw), 응력, 합성 단면은 계산하지 않는다. Ixx, Iyy는 도심을 지나는 x, y축 기준이며 주축 기준이 아니다.
> - 이 프로그램은 어떠한 보증 없이 "있는 그대로" 제공된다. 입력 오류, 결과의 해석, 설계와 시공을 포함한 **모든 사용과 그 결과에 대한 책임은 전적으로 사용자에게 있으며**, 작성자는 이 프로그램의 사용으로 생긴 어떠한 손해에 대해서도 책임지지 않는다.

## Installation

Python 3.11 이상과 numpy, numba, pillow, ezdxf가 필요하다.

1. 저장소를 내려받고 폴더로 이동한다.

```bash
git clone https://github.com/Memorhee/SectionBEM.git
cd SectionBEM
```

2. conda 환경을 만들고 활성화한다.

```bash
conda create -n sectionbem -c conda-forge python numpy numba pillow ezdxf
conda activate sectionbem
```

conda를 쓰지 않으면 venv와 pip로도 된다.

```bash
python -m venv .venv
.venv\Scripts\activate
pip install numpy numba pillow ezdxf
```

3. 설치를 확인한다.

```bash
python -m spc check examples/plate_with_holes.toml
```

## 실행

실행할 때 쓰는 이름은 `spc`(section property calculator)이다.

```bash
python -m spc run examples/plate_with_holes.toml
```

결과(그림, CSV, JSON, 입력 사본)는 `run/plate_with_holes/`에 저장된다. CSV는 엑셀에서 바로 열린다. 여러 단면을 한 번에 계산하면 전체 값을 모은 `run/results.csv`도 생긴다.

| 명령 | 설명 |
|---|---|
| `check 파일.toml` | 입력 검사만 |
| `preview 파일.toml` | 형상 그림만 |
| `run 파일` | 계산. TOML과 DXF 모두 되고, 여러 파일이나 `"examples/*.toml"`도 된다 |
| `import 도면.dxf` | 계산하지 않고 TOML로 변환만 |

### DXF 도면으로 계산

```bash
python -m spc run examples/two_sections.dxf
```

단면이 여러 개면 나눠서 계산하고 `run/two_sections-1/`, `run/two_sections-2/`에 저장한다. 도면에 단위가 없거나 테두리가 있으면 옵션을 붙인다.

```bash
python -m spc run 도면.dxf --units mm --layer 단면레이어
```

DWG는 읽지 못하므로 CAD에서 DXF로 저장한다.

### 옵션

| 옵션 | 설명 |
|---|---|
| `--run-dir 폴더` | 결과 저장 위치 지정 (`check` 제외) |
| `--units mm` | DXF 도면에 단위 정보가 없을 때 |
| `--layer 이름` | DXF에서 이 레이어만 읽기. 도면 테두리가 있으면 필요하다 |

나머지는 `python -m spc run -h`처럼 확인한다.

## 검증

`foundation`을 유한요소 프로그램 sectionproperties와 비교했다. A, Ixx, Iyy는 같고 J 차이는 0.0024 %다. 자세한 값은 [verification/comparison.md](verification/comparison.md)에 있다.

## Claude Code Skill (`/sectionbem`)

Claude Code로 이 폴더를 열고 `/sectionbem`을 입력하면 된다. 스킬은 `.claude/skills/`에 들어 있어 따로 설치하지 않는다. Python 환경(위 Installation)은 미리 갖춰야 한다.

치수를 글로 적어도 되고, 치수가 적힌 그림(도면 캡처, 사진, 손그림)이나 DXF 파일을 첨부해도 된다. 그림에 없는 치수는 되묻는다.

### 예: H형강

프롬프트

```
/sectionbem H-300x150x6.5x9 J 얼마야
```

| 단계 | 내용 |
|---|---|
| 되물을 것 | 필렛 반경 r (규격표 값 13을 제안) |
| 답 | 네 |
| 결과 | J = 122700 mm⁴, 단면 성질 표와 그림 |

AI의 실제 질문은 다를 수 있다.
