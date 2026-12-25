# SectionBEM

[한국어](README.md) | **English**

Computes the torsion constant J, area, second moments of area and centroid of cross-sections of arbitrary shape from dimensions, a picture or a DXF drawing.

- **No coding.** Write the corner coordinates and fillet radii in a TOML file and run one command.
- **Words or a picture are enough.** Tell the Claude Code skill the dimensions or give it a picture of the section. It asks for missing dimensions, writes the input and runs the calculation.
- **Reads DXF.** Loose lines and arcs are joined into closed outlines, and several sections in one drawing are read separately. If an outline cannot be joined, the location is reported.
- **Catches input mistakes.** Crossing lines, fillets that do not fit, suspicious units and more are checked before the calculation.
- **No mesh tuning.** J is found with the boundary element method (BEM), so the interior is not meshed.

![Sample result](examples/plate_with_holes.png)

> **Notice and disclaimer**
> - The shear centre, warping constant (Iw), stresses and composite sections are not computed. Ixx and Iyy are about the x and y axes through the centroid, not the principal axes.
> - This program is provided "as is", without warranty of any kind. **All use of it and all consequences of that use are solely the user's responsibility**, including input errors, interpretation of the results, design and construction. The author is not liable for any damage arising from its use.

## Installation

Python 3.11 or later with numpy, numba, pillow and ezdxf is required.

1. Download the repository and enter its folder.

```bash
git clone https://github.com/Memorhee/SectionBEM.git
cd SectionBEM
```

2. Create and activate a conda environment.

```bash
conda create -n sectionbem -c conda-forge python numpy numba pillow ezdxf
conda activate sectionbem
```

Without conda, use venv and pip.

```bash
python -m venv .venv
.venv\Scripts\activate
pip install numpy numba pillow ezdxf
```

3. Check the installation.

```bash
python -m spc check examples/plate_with_holes.toml
```

## Usage

The program is run under the name `spc` (section property calculator).

```bash
python -m spc run examples/plate_with_holes.toml
```

The results (picture, CSV, JSON and a copy of the input) are saved in `run/plate_with_holes/`. The CSV opens directly in Excel. If several sections are computed at once, `run/results.csv` collects all values.

| Command | Description |
|---|---|
| `check FILE.toml` | Check the input only |
| `preview FILE.toml` | Draw the shape only |
| `run FILE` | Compute a TOML or DXF file. Several files or `"examples/*.toml"` also work |
| `import DRAWING.dxf` | Convert to TOML without computing |

### Calculating from a DXF drawing

```bash
python -m spc run examples/two_sections.dxf
```

Several sections in one drawing are computed separately and saved in `run/two_sections-1/` and `run/two_sections-2/`. Add options if the drawing has no units or has a frame.

```bash
python -m spc run drawing.dxf --units mm --layer section_layer
```

DWG cannot be read; save it as DXF in your CAD program.

### Options

| Option | Description |
|---|---|
| `--run-dir DIR` | Where to save the results (not for `check`) |
| `--units mm` | DXF: when the drawing has no unit information |
| `--layer NAME` | DXF: read this layer only. Needed when the drawing has a frame |

For the rest, see for example `python -m spc run -h`.

## Verification

`foundation` was compared with the finite element program sectionproperties. A, Ixx and Iyy agree, and J differs by 0.0024 %. The values are in [verification/comparison.en.md](verification/comparison.en.md).

## Claude Code Skill (`/sectionbem`)

Open this folder in Claude Code and type `/sectionbem`. The skill is in `.claude/skills/`, so it needs no separate installation. The Python environment (see Installation) must be set up first.

Give the dimensions as text, or attach a dimensioned picture (drawing screenshot, photo or hand sketch) or a DXF file. The skill asks for dimensions that are missing, and answers in the language you write in.

### Example: H-section

Prompt

```
/sectionbem What is J of H-300x150x6.5x9?
```

| Step | Contents |
|---|---|
| Question | Fillet radius r (suggests 13, the value in the standard tables) |
| Answer | Yes |
| Result | J = 122700 mm⁴, a table of section properties and a picture |

The actual questions may differ.
