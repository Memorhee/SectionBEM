# DXF로 입력하기

```powershell
python -m spc import 도면.dxf
```

`run/<도면>/<도면>.toml`이 생긴다. 이 TOML로 SKILL.md의 2단계(check, preview 확인)부터 이어서 진행한다. 치수와 필렛은 도면에서 읽으므로 묻지 않는다.

옵션: `--units mm`, `--layer 이름`(여러 번 가능), `--gap-tol 값`, `--arc-deg 2`, `--origin auto|keep|center`, `--force`(덮어쓰기)

- 단면이 여러 개면 `run/<도면>-1/<도면>-1.toml`, `run/<도면>-2/<도면>-2.toml`로 나뉜다(윗줄부터, 왼쪽에서 오른쪽). `python -m spc run "run/<도면>-*/*.toml"`로 한 번에 계산한다.
- `note:`로 나온 내용(무시한 요소, 이어 붙인 틈, 원점 이동)은 결과의 경고에 적는다.
- DWG는 읽지 못한다. CAD에서 DXF로 저장해 달라고 한다.

| 메시지 | 조치 |
|---|---|
| `the drawing has no units` | 단위를 묻고 `--units`로 준다 |
| `CHECK: ... may be a drawing frame` | 테두리가 외곽으로 읽혔을 수 있다. preview를 보고, 맞으면 `--layer`로 단면만 읽는다 |
| `open end at (x, y)` | 윤곽이 끊겼다. 좌표와 틈 크기를 알리고, `--gap-tol`로 이을지 도면을 고칠지 묻는다 |
| `... ends on the middle of ...` | 선이 다른 선 중간에 닿는다. CAD에서 TRIM이 필요하다고 알린다 |
| `N pieces meet at (x, y)` | 보조선이 섞였다. `--layer`로 빼거나 도면을 고쳐야 한다 |
| `two outlines touch or cross` | 외곽끼리 닿거나 겹친다. 하나로 합치거나 떼어야 한다 |
| `a shape inside a hole` | 구멍 안에 단면이 또 있다. 바깥이 테두리면 `--layer`로 뺀다 |
