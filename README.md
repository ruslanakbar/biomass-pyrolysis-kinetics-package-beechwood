# European beech (*Fagus sylvatica*) 0-D pyrolysis kinetics: CRECK/RAC-aligned mechanism and Grønli TGA benchmark

This repository provides a 0-D, prescribed-temperature implementation of a CRECK biomass pyrolysis mechanism in the TGA primary-devolatilization setting (no extra intra-particle charring blend; sugar formation active), with cellulose activation constants taken from Anca-Couce & Obernberger (2016), who validated their scheme against beech TGA data. It is compared with the European beech experiment of Grønli, Várhegyi and Di Blasi (2002): 5 mg, nitrogen, 30 min at 383 K, 5 K/min to 773 K. With a species-specific *Fagus sylvatica* lignin split (Alt 2006, as compiled in Ranzi et al. 2017, Table S1), holocellulose allocated 42:36 from Grønli's 78 % lump and typical hardwood composition, and a 50:50 extractives default, the model DTG peak is 622.08 K (digitized experiment 621 K, Table 2A reports 622 K) and the organic residue is 0.1948 daf against a derived experimental organic residue of 0.1827 daf (Grønli prints 0.186 including 0.4 % ash). Kinetic parameters were not adjusted to these data. The comparison does not validate packed-bed or CFD use.

![European beech TGA benchmark](figures/beech_tga_benchmark.png)

---

## 1. Physical & Operational Scope

### Dual-Regime Modeling Boundary
Biomass pyrolysis kinetics exhibit distinct phenomenological regimes depending on the length scale and physical operating conditions (Anca-Couce et al., 2017; Anca-Couce, 2016):
1. **Micro-Scale TGA Chemical Devolatilization (assessed here):**
   Under high carrier purge (150 mL/min N₂) and small sample mass (5 mg thin layer), intra-particle residence time of primary volatiles is minimized. This corresponds to the primary devolatilization limit ($x = 0$; zero secondary intra-particle charring augmentation) and active sugar/levoglucosan volatilization channels ($R_{03}$).
2. **Macro-Scale Packed-Bed / CFD Regime (unvalidated and separate):**
   In dense packed beds or single large particles ($d_p > 1\text{ mm}$), intra-pore secondary cracking and tar repolymerization yield elevated charring ($x = 0.1\text{--}0.4$), coupled with interphase heat and mass transport. **This repository assesses only the intrinsic chemical devolatilization wave in the 0-D TGA limit.** The comparison does not validate packed-bed CFD models.

*Regime Note:* Dimensionless Biot ($Bi$) and Pyrolysis ($Py$) numbers are not asserted because Grønli et al. (2002) did not report particle dimensions or pan geometry. Chemical kinetic control is justified strictly by the authors' stated experimental design intent (5 mg sample swept by 150 mL/min purge gas to avoid transport limitations).

---

## 2. Chemical Kinetic Mechanism Architecture

The kinetic scheme in `mechanism/beech_pyrolysis_tga.yaml` is a **68-species, 42-reaction CRECK realization (RAC-V3-aligned)** in Cantera YAML format (upstream CRECK commit `640d5b492d849e33c08bfbbd9d3de25dd074c9a4`), incorporating:
* **Cellulose Activation ($R_{01}$):**
  Arrhenius rate parameters ($A = 8.0 \times 10^{13}\text{ s}^{-1}$, $E_a = 192.506\text{ kJ/mol} = 46.01\text{ kcal/mol}$) are transplanted from Anca-Couce & Obernberger (2016), who validated their scheme against beech TGA data, onto CRECK's two-step `CELL => CELLA` activation topology (the original RAC-2016 scheme was a single-step model without the `CELLA` intermediate).
* **Active Sugar Formation ($R_{03}$):**
  $R_{03}$: `CELLA => 0.6 LVG + 0.2 C6H10O5 + 0.2 LVGS` active in TGA mode ($x = 0$).
* **Metaplast Decomposition ($R_{22}\text{--}R_{30}$):**
  Reactions representing the thermal release of trapped metaplast pools from Debiagi et al. (2018) Table 1.
* **Thermodynamics:**
  Standard piecewise NASA-7 polynomials with mid-point continuity at 1000 K and net calorific value (NCV) consistency.

### Cantera Usage & Phase Physics
In `beech_pyrolysis_tga.yaml`, species are declared under an `ideal-gas` phase definition to enable parsing by `cantera.Solution`. However, **the 0-D benchmark runner does not treat condensed biomass constituents as a gas reactor mixture**. `cantera.Solution` is utilized strictly to parse reaction stoichiometry, Arrhenius kinetic rate constants, and thermodynamic tables. The 0-D benchmark runner integrates custom stiff ordinary differential equations directly in terms of mass fractions for solid, liquid-intermediate, and gaseous species.

---

## 3. Feedstock Specification & Benchmark Results

Grønli et al. (2002) characterized their European beech sample as **78 wt% holocellulose (evaluated by difference), 20 wt% lignin, and 2 wt% total extractives**, with **0.4 wt% inorganic ash**.

The printed final residue at 773 K is **0.186 dry whole mass fraction**. On a dry-ash-free (daf) organic basis, the derived experimental target is:
$$Y_{\mathrm{daf}} = \frac{0.186 - 0.004}{1 - 0.004} = 0.182731\text{ daf}$$

### Benchmark Comparison Table

| Feedstock Specification | Lignin Composition<br>`LIG-C : LIG-H : LIG-O` | Holocellulose Allocation<br>`CELL : XYHW` | Extractives Split<br>`TGL : TANN` | Solid Yield ($Y_{\mathrm{daf}}$) | Excess vs Derived Organic Target ($0.1827\text{ daf}$) | DTG Peak Temp ($T_{\mathrm{peak}}$) | Evidence Classification |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Adopted Feedstock** | 1.0 : 89.7 : 9.3<br>(*Fagus sylvatica*) | 42 : 36<br>(experimental mean) | 50 : 50<br>(model default) | **0.1948** | **+6.59%**<br>(envelope: +3.39% to +9.79%) | **622.08 K**<br>(+1.08 K vs 621.0 K) | Species-specific isolated lignin (Alt 2006 / Ranzi 2017 Table S1) combined with experimental mean holocellulose allocation. |
| **Average Hardwood Bound** | 17.0 : 51.1 : 32.0<br>(19-hardwood avg) | 42 : 36<br>(experimental mean) | 50 : 50<br>(model default) | **0.2059** | **+12.67%** | **621.81 K**<br>(+0.81 K vs 621.0 K) | Broad 19-hardwood consensus average (Ranzi et al. 2017 Table S1); conservative upper bound. |
| **Sensitivity Corner** | 1.0 : 89.7 : 9.3<br>(*Fagus sylvatica*) | 44 : 34<br>(upper cellulose) | 100 : 0<br>(TGL only) | **0.1829** | **+0.08%** | **622.13 K**<br>(+1.13 K vs 621.0 K) | Sensitivity parameter check at extreme envelope boundaries; uncalibrated. |

### Extractives Envelope
Grønli et al. (2002) reported 2.0 wt% unfractionated extractives. In predictive modeling, extractives are split between lipid (`TGL`) and phenolic/tannin (`TANN`) surrogates (Debiagi et al., 2015). A 50:50 ratio is the standard model default. On the adopted *Fagus* lignin and 42:36 holocellulose, the extractives envelope spans from **+3.39%** ($Y_{\mathrm{daf}} = 0.1889$, triglyceride-only) to **+9.79%** ($Y_{\mathrm{daf}} = 0.2006$, tannin-only).

---

## 4. Known Scientific Limitations

1. **Experimental Uncertainty:** Grønli et al. (2002) presented single-run thermograms without published experimental standard error bounds on the final residue $Y_{773}$.
2. **Lignin Sample Size:** The species-specific *Fagus sylvatica* isolated lignin characterization compiled in Ranzi et al. (2017) Table S1 is derived from an analytical milled-wood lignin sample (Alt, 2006; $n = 1$). Isolation procedures may alter ether linkage distributions relative to native protolignin.
3. **Holocellulose Allocation:** The 42:36 cellulose-to-hemicellulose split is an evidence-based allocation of Grønli's 78 wt% holocellulose lump based on typical hardwood ranges (~42% cellulose; Fengel & Wegener, 1984/1989), not an analytical fractionation of the specific TGA sample.
4. **Scale Invariance:** Good agreement under 0-D TGA conditions does not validate packed-bed CFD simulations where heat transfer, tar cracking, and gasification take place.

---

## 5. Repository Structure

```text
biomass-pyrolysis-kinetics-package-beechwood/
├── README.md                           # Documentation and benchmark report
├── LICENSE                             # MIT License for software and documentation
├── NOTICE                              # Third-party notices (CRECK/POLIMI kinetics, ACS digitized data)
├── CITATION.cff                        # Machine-readable software citation metadata
├── pyproject.toml                      # Standard Python packaging configuration
├── requirements.txt                    # Pinned pip dependencies
├── environment.yml                     # Conda environment definition
├── run_benchmark.py                    # 0-D TGA benchmark runner (CLI)
├── expected_results.json               # Double-precision numerical regression oracle
├── mechanism/
│   ├── beech_pyrolysis_tga.yaml        # Cantera mechanism (68 species, 42 reactions)
│   └── SHA256SUMS                      # Mechanism integrity checksums
├── data/
│   ├── gronli_2002_beech_TG.csv        # Digitized experimental mass loss curve
│   ├── gronli_2002_beech_DTG.csv       # Digitized experimental devolatilization rate curve
│   └── provenance.txt                  # Digitization details and uncertainty
├── figures/
│   └── beech_tga_benchmark.png         # Generated comparison plot
├── tests/
│   └── test_benchmark_smoke.py         # Automated smoke and regression test suite
└── scripts/
    └── verify_hygiene.py               # Repository cleanliness and process verification gate
```

---

## 6. Getting Started

### Installation

#### Using Conda (Recommended for cross-platform Cantera support):
```bash
conda env create -f environment.yml
conda activate biomass-pyrolysis-kinetics-package-beechwood
```

#### Using Pip:
```bash
pip install -r requirements.txt
```

### Running the Benchmark

Execute the default benchmark (runs the Adopted Feedstock and updates the validation figure):
```bash
python3 run_benchmark.py
```

Run the complete sensitivity suite (Adopted Feedstock, Average Hardwood Bound, and Sensitivity Corner):
```bash
python3 run_benchmark.py --sensitivity
```

Verify numerical results against the double-precision regression oracle:
```bash
python3 run_benchmark.py --check-expected
```

Execute the automated test suite:
```bash
python3 tests/test_benchmark_smoke.py
```

Run the repository cleanliness gate:
```bash
python3 scripts/verify_hygiene.py
```

---

## 7. How to Cite

When using this package, please distinguish citations between the software, the experimental dataset, and the underlying kinetic schemes:

### 1. This Benchmark Software
```text
Akbarzade, R. (2026). European beech (Fagus sylvatica) 0-D pyrolysis kinetics: CRECK/RAC-aligned mechanism and Grønli TGA benchmark (Version 0.1.0) [Computer software]. https://github.com/ruslanakbar/biomass-pyrolysis-kinetics-package-beechwood
```

### 2. Experimental Benchmark Dataset
```text
Grønli, M. G., Várhegyi, G., & Di Blasi, C. (2002). Thermogravimetric Analysis and Devolatilization Kinetics of Wood. Industrial & Engineering Chemistry Research, 41(17), 4201–4208. https://doi.org/10.1021/ie0201157
```

### 3. Underlying Kinetic Schemes & Characterization
* **Primary Devolatilization Scheme & Cellulose Activation:**
  - Anca-Couce, A., & Obernberger, I. (2016). Application of a detailed biomass pyrolysis kinetic scheme to hardwood and softwood torrefaction. *Fuel*, 167, 158–167. https://doi.org/10.1016/j.fuel.2015.11.062
  - Anca-Couce, A., Sommersacher, P., & Scharler, R. (2017). Online experiments and modelling with a detailed reaction scheme of single particle biomass pyrolysis. *Journal of Analytical and Applied Pyrolysis*, 127, 411–425. https://doi.org/10.1016/j.jaap.2017.07.008
* **CRECK Biomass Pyrolysis Kinetic Architecture:**
  - Ranzi, E., Cuoci, A., Faravelli, T., Frassoldati, A., Migliavacca, G., Pierucci, S., & Sommariva, S. (2008). Chemical Kinetics of Biomass Pyrolysis. *Energy & Fuels*, 22(6), 4292–4300. https://doi.org/10.1021/ef800551t
  - Ranzi, E., Debiagi, P. E. A., & Frassoldati, A. (2017). Mathematical Modeling of Fast Biomass Pyrolysis and Bio-Oil Formation. Note I: Kinetic Mechanism of Biomass Pyrolysis. *ACS Sustainable Chemistry & Engineering*, 5(4), 2867–2881. https://doi.org/10.1021/acssuschemeng.6b03096
* **Extractives & Secondary Charring:**
  - Debiagi, P. E. A., Pecchi, C., Gentile, G., Frassoldati, A., Cuoci, A., Faravelli, T., & Ranzi, E. (2015). Extractives Extend the Applicability of Multistep Kinetic Scheme of Biomass Pyrolysis. *Energy & Fuels*, 29(10), 6544–6555. https://doi.org/10.1021/acs.energyfuels.5b01753
  - Debiagi, P. E. A., Gentile, G., Cuoci, A., Frassoldati, A., Ranzi, E., & Faravelli, T. (2018). A predictive model of biochar formation and characterization. *Journal of Analytical and Applied Pyrolysis*, 134, 326–335. https://doi.org/10.1016/j.jaap.2018.06.022

---

## 8. Bibliography

1. **Alt (2006).** Elemental composition of isolated *Fagus sylvatica* milled wood lignin, as compiled in Ranzi et al. (2017), *ACS Sustainable Chemistry & Engineering*, 5(4), 2867–2881, Supplementary Material Table S1 (*Fagus sylvatica* row).
2. **Anca-Couce, A. (2016).** Reaction mechanisms and multi-scale modelling of lignocellulosic biomass pyrolysis. *Progress in Energy and Combustion Science*, 53, 41–79. [DOI: 10.1016/j.pecs.2015.10.002](https://doi.org/10.1016/j.pecs.2015.10.002).
3. **Anca-Couce, A., & Obernberger, I. (2016).** Application of a detailed biomass pyrolysis kinetic scheme to hardwood and softwood torrefaction. *Fuel*, 167, 158–167. [DOI: 10.1016/j.fuel.2015.11.062](https://doi.org/10.1016/j.fuel.2015.11.062).
4. **Anca-Couce, A., Sommersacher, P., & Scharler, R. (2017).** Online experiments and modelling with a detailed reaction scheme of single particle biomass pyrolysis. *Journal of Analytical and Applied Pyrolysis*, 127, 411–425. [DOI: 10.1016/j.jaap.2017.07.008](https://doi.org/10.1016/j.jaap.2017.07.008).
5. **Debiagi, P. E. A., Pecchi, C., Gentile, G., Frassoldati, A., Cuoci, A., Faravelli, T., & Ranzi, E. (2015).** Extractives Extend the Applicability of Multistep Kinetic Scheme of Biomass Pyrolysis. *Energy & Fuels*, 29(10), 6544–6555. [DOI: 10.1021/acs.energyfuels.5b01753](https://doi.org/10.1021/acs.energyfuels.5b01753).
6. **Debiagi, P. E. A., Gentile, G., Cuoci, A., Frassoldati, A., Ranzi, E., & Faravelli, T. (2018).** A predictive model of biochar formation and characterization. *Journal of Analytical and Applied Pyrolysis*, 134, 326–335. [DOI: 10.1016/j.jaap.2018.06.022](https://doi.org/10.1016/j.jaap.2018.06.022).
7. **Fengel, D., & Wegener, G. (1984/1989).** *Wood: Chemistry, Ultrastructure, Reactions*. Walter de Gruyter, Berlin / New York.
8. **Grønli, M. G., Várhegyi, G., & Di Blasi, C. (2002).** Thermogravimetric Analysis and Devolatilization Kinetics of Wood. *Industrial & Engineering Chemistry Research*, 41(17), 4201–4208. [DOI: 10.1021/ie0201157](https://doi.org/10.1021/ie0201157).
9. **Ranzi, E., Cuoci, A., Faravelli, T., Frassoldati, A., Migliavacca, G., Pierucci, S., & Sommariva, S. (2008).** Chemical Kinetics of Biomass Pyrolysis. *Energy & Fuels*, 22(6), 4292–4300. [DOI: 10.1021/ef800551t](https://doi.org/10.1021/ef800551t).
10. **Ranzi, E., Debiagi, P. E. A., & Frassoldati, A. (2017).** Mathematical Modeling of Fast Biomass Pyrolysis and Bio-Oil Formation. Note I: Kinetic Mechanism of Biomass Pyrolysis. *ACS Sustainable Chemistry & Engineering*, 5(4), 2867–2881. [DOI: 10.1021/acssuschemeng.6b03096](https://doi.org/10.1021/acssuschemeng.6b03096).
