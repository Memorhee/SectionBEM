# Verification: comparison with sectionproperties

[한국어](comparison.md) | **English**

SectionBEM (boundary element method) was compared with the finite element program [sectionproperties](https://github.com/robbievanleeuwen/section-properties) 3.10.2. Both programs were given exactly the same polygon (the shape after dividing the fillets into points), so any difference comes from the analysis method alone.

| Section | Shape |
|---|---|
| `foundation` | Two-cell hollow section, 20 x 9 m, with fillets |

## Results

The SectionBEM values use the default settings (`n_elements = 4000`). The sectionproperties values use the finest mesh tested (27,689 triangles).

| Section | Property | SectionBEM | sectionproperties | Difference |
|---|---|---|---|---|
| `foundation` | A (m²) | 92.581172 | 92.581172 | none |
| | Ixx (m⁴) | 925.7962 | 925.7962 | none |
| | Iyy (m⁴) | 3446.2192 | 3446.2192 | none |
| | **J (m⁴)** | **2495.0585** | **2495.1176** | **0.0024 %** |

"none" means that the values agree to 8 significant digits.
