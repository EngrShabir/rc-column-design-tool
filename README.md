# RC Column Design Tool — MVP

**ACI 318-19 | Preliminary Design | Streamlit Web App**

A clean, focused reinforced concrete column design tool built for structural engineers.

---

## Features

- **P-M Interaction Diagram** — strain compatibility, Whitney stress block (ACI 318-19)
- **Rectangular & Circular columns** — correct geometry for both
- **Biaxial bending** — SRSS resultant (circular exact, rectangular conservative)
- **Moment magnification** — non-sway δns (ACI §6.6.4.5)
- **Minimum eccentricity** — ACI §6.6.4.5.4
- **Reinforcement ratio check** — ACI §10.6.1.1
- **Downloadable summary report** (.txt)

## Engineering Basis

| Feature | Reference |
|---|---|
| P-M diagram | ACI 318-19 §22.2, §22.4 |
| Whitney stress block | ACI §22.2.2 |
| φ factor | ACI Table 21.2.2 |
| Circular segment geometry | Wight & MacGregor, Ch.11 |
| Moment magnification (non-sway) | ACI §6.6.4.5 |
| Min eccentricity | ACI §6.6.4.5.4 |
| Rebar limits | ACI §10.6.1.1 |

## ⚠️ Disclaimer

This tool is for **preliminary design and educational purposes only**.  
Final design must be verified by a licensed structural engineer.

---

## Installation

```bash
pip install -r requirements.txt
streamlit run app.py
```

## Project Structure

```
rc_column_mvp/
│
├── app.py                  # Streamlit UI
├── requirements.txt
│
└── core/
    ├── materials.py        # f'c, fy, β1, φ, Ec
    ├── section.py          # Geometry, rebar layouts
    ├── pm_interaction.py   # P-M diagram engine
    └── checks.py           # UC, biaxial, slenderness, status
```

## Author

**Shabir Ahmad** | Digital Engineering | [GitHub](https://github.com/EngrShabir)
