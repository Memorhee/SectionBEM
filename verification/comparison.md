# 검증: sectionproperties와 비교

**한국어** | [English](comparison.en.md)

SectionBEM(경계요소법)의 결과를 유한요소 프로그램 [sectionproperties](https://github.com/robbievanleeuwen/section-properties) 3.10.2와 비교했다. 두 프로그램에 똑같은 다각형(필렛을 점으로 나눈 뒤의 형상)을 넣었으므로 차이는 해석 방법에서만 생긴다.

| 단면 | 형상 |
|---|---|
| `foundation` | 2실 중공 단면 20 x 9 m, 필렛 있음 |

## 결과값

SectionBEM은 기본 설정(`n_elements = 4000`), sectionproperties는 가장 촘촘한 메시(삼각형 27,689개)의 값이다.

| 단면 | 항목 | SectionBEM | sectionproperties | 차이 |
|---|---|---|---|---|
| `foundation` | A (m²) | 92.581172 | 92.581172 | 없음 |
| | Ixx (m⁴) | 925.7962 | 925.7962 | 없음 |
| | Iyy (m⁴) | 3446.2192 | 3446.2192 | 없음 |
| | **J (m⁴)** | **2495.0585** | **2495.1176** | **0.0024 %** |

"없음"은 유효숫자 8자리까지 같다는 뜻이다.
