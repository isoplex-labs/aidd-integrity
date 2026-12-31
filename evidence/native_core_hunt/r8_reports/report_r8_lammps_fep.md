> **Archival Curation Note**: Mapped into `../native_core_candidates_r8.csv` and `Supplementary Data S1/S2` as **15 active `HEAD`-unfixed items (`NC-461`–`NC-475`, M01–M05 & M07–M16)** and **5 verified clean controls (`NEG-112`–`NEG-116`)**. Item `M06` (cinnabar joint ABFE/RBFE objective convention) was conservatively excluded from `live_hit` during registry curation.

# Numerical accuracy and conservation in five molecular simulation and analysis libraries

**CPU benchmark · 31 December 2026**

Sixteen tests exposed reproducible discrepancies in successful runs. Five controls agreed with independent calculations to reference precision. The largest effects included a twofold error in a scaled 1–4 force, a spurious significance call for identical predictions, loss of a peptide isotope label, a 40% excess in a rare-event rate and a 260.50 kJ mol⁻¹ shift at an MM endpoint.

The cases isolate individual observables at the tested revisions. Effects on a trajectory, an ensemble free energy or a prospective ligand ranking require separate sampling. **M06 depends on the statistical objective.** It measures the effect of supplying absolute restraints to a default relative fit when a joint fit is intended. NEG-2 checks the relative objective on its own. M14 groups two complementary probes of parameter offsets. The openmm-ml tests measure system construction with an analytic test potential, so they make no claim about trained model accuracy.

## Versions and provenance

All five identifiers were read with `git rev-parse HEAD`. The Python package versions are the installed distribution versions. The short development labels come from the prepared builds.

| Package | Version | Commit | Base directory for source locations |
|---|---|---|---|
| LAMMPS | 30 Dec 2026, Release, serial | `5cf3a5fda1a389d8aa91bad5f6abd753a84c89e1` | `src/` |
| cinnabar | `0.1.dev1+gfdd8a78` | `fdd8a78d1f0a32f71f9da987ccb55ecfa51b836b` | `cinnabar/` |
| gufe | `0.1.dev1+g2a16289` | `2a162894b87aafafedc5b2322197e51833677471` | `src/gufe/` |
| deeptime | `0.1.dev1+ga677b50` | `a677b5084a7f0ad00ed665c86a4d8ce57c073753` | `src/deeptime/` |
| openmm-ml | `openmmml 1.9` | `3096b77f31b1aa8d4d68ee9f29acf921f7668987` | `openmmml/` |

For 43 selected source and fixture files, the local Git object hash matched the corresponding tree entry at HEAD. The 15 LAMMPS checks used direct file hashes because the supplied source tree had no populated index. The selected installed Python modules matched the corresponding source files byte for byte. The prebuilt executable reported the date above and had SHA-256 `812631e23a9ff6f15646c989019a6bc4f190f2f63f8ac72a846d0daf565c59e2`. This identifies the binary used. No independent rebuild was performed.

Both environments used Python 3.12.16, NumPy 2.5.5, SciPy 1.18.1, RDKit 2026.3.1 and NetworkX 3.7. The main environment used pandas 3.1.2, scikit-learn 1.10.0, OpenFF Units 0.5.0, Pint 0.26.2 and OpenMM 8.4.0. The separate openmm-ml environment used OpenMM 8.6.1. OpenMM energies and forces were evaluated on its CPU **Reference** platform.

## Results at a glance

Paths below are relative to the package bases above. LAMMPS uses kcal mol⁻¹, Å and kcal mol⁻¹ Å⁻¹. cinnabar uses kcal mol⁻¹. OpenMM uses kJ mol⁻¹, nm and kJ mol⁻¹ nm⁻¹. Kinetic times use lag steps unless explicitly given in frames. Values in this table are rounded. Each linked card gives the measured output and the reference calculation.

| ID | Package | Source | Test | Observed | Reference | Scientific consequence |
|---|---|---|---|---:|---:|---|
| [M01](#m01) | LAMMPS | `FEP/pair_lj_cut_coul_long_soft.cpp:484` | r-RESPA 1–4 force | 0.01028900 | 0.00514450 | The outer step doubles this torsional contact force. |
| [M02](#m02) | LAMMPS | `FEP/pair_lj_cut_coul_long_soft.cpp:174–175` | Ewald split change at λ = 0.5, ΔU / ΔF | −1.17921 / −1.36655 | 0 / 0 | Alchemical work can depend on a numerical tuning parameter. |
| [M03](#m03) | LAMMPS | `FEP/pair_lj_class2_coul_cut_soft.cpp:484–485` | Class II energy after PairIJ reload | 0 | −5.888832 | Reloading drops interactions between the two cutoffs. |
| [M04](#m04) | cinnabar | `compare.py:191–201` | Paired bootstrap, identical MUE | p = 0, significant | p = 1, tied | A model comparison reports a false winner. |
| [M05](#m05) | cinnabar | `femap.py:991–996` | Cycle error after reversing replicate order | 1.2 or 5.55×10⁻¹⁷ | 0.6 pooled | The choice of suspect cycle changes with row order. |
| [M06](#m06) | cinnabar | `estimators.py:413–416` | Joint ABFE/RBFE fit, Me − Ph | 0.800000 | 0.457143 | Input absolute restraints have no influence on the estimated contrast. |
| [M07](#m07) | gufe | `components/smallmoleculecomponent.py:281–285` | E/Z descriptors after JSON and stereo cleanup | 0 of 2 | 2 of 2 | Distinct isomers yield one unspecified SMILES. |
| [M08](#m08) | gufe | `components/proteincomponent.py:625–634` | ¹³C Ala–Gly exact mass, Da | 146.06914218 | 147.07249702 | Labelled and unlabelled peptides share a key. |
| [M09](#m09) | gufe | `components/proteincomponent.py:295–315` | Fe(II) charge increment, e | +3 | +2 | An oxidation state and system charge change on import. |
| [M10](#m10) | deeptime | `markov/tools/analysis/dense/_hitting_probability.py:35–45` | Eventual hitting probability from state 0 | 0 | 1 | A reachable product appears inaccessible. |
| [M11](#m11) | deeptime | `markov/tools/analysis/_assessment.py:119` | Driven cycle, backward committor / MFPT | 0.25 / 51,622,203 | 0.75 / 72,271,084 | Reactive current is lost at the intermediate state. |
| [M12](#m12) | deeptime | `markov/tools/analysis/dense/_sensitivity.py:185–196` | Leading finite timescale slope | 1.11×10⁻¹⁶ | −32.221306 | Sensitivity analysis can miss the dominant kinetic mode. |
| [M13](#m13) | deeptime | `decomposition/_score.py:95–101` | TICA, one-mode VAMP-2 | 1.3025 | 1.5625 | Truncation scores a different projection. |
| [M14](#m14) | openmm-ml | `embeddings/utilities.py:450–473` and `embeddings/mechanicalembedding.py:149` | Charge offset at λ = 0 / 1–4 residual at mixed endpoint | −347.64477 / −6.97957 | −87.14079 / 0 | Perturbations disappear or leak across the ML boundary. |
| [M15](#m15) | openmm-ml | `embeddings/utilities.py:154–155` | Wrapped link, cap x / energy | 2.843 / 3.20045 | 3.057 / 0.07605 | A lattice translation changes the capping geometry. |
| [M16](#m16) | openmm-ml | `embeddings/utilities.py:504–505` | TIP3P reaction field at λ = 0, U / Fₓ | −19.35016 / −241.59715 | −19.67557 / −247.15119 | The interpolated energy misses part of the MM electrostatics. |
| [NEG-1](#neg-1) | LAMMPS | `FEP/compute_fep.cpp:341–342` | Soft LJ perturbation, ΔU / Boltzmann factor | −0.01946853 / 1.033196 | −0.01946853 / 1.033196 | Single-configuration FEP weight agrees. |
| [NEG-2](#neg-2) | cinnabar | `estimators.py:367–377` | Relative MLE, Me → Ph / propagated SD | −0.8 / 0.16329932 | −0.8 / 0.16329932 | Direction, units and covariance are consistent. |
| [NEG-3](#neg-3) | gufe | `components/smallmoleculecomponent.py:325–330` | Tetrahedral labels retained / max Δx, Å | 2 of 2 / 0 | 2 of 2 / 0 | Charge and mass labels also survive. |
| [NEG-4](#neg-4) | deeptime | `markov/msm/_markov_state_model.py:632` | Equilibrium MFPT, frames | 100.00000000000003 | 100 | Detailed balance and flux agree after time conversion. |
| [NEG-5](#neg-5) | openmm-ml | `mlpotential.py:402–427` | Triclinic hybrid at λ = 0.5, U | −0.06309107491367255 | −0.06309107491367257 | The analytic energy, gradient and total force agree. |

## How to reproduce the tests

The five prepared drivers (`phys.py`, `cinn.py`, `chem.py`, `kin.py` and `bridge.py`) ran first. The scripts below retain their probes and add independent controls. Run from a fresh working directory containing the five named source checkouts, the compiled `lammps/build/lmp`, and the two matching environments. The gufe cards use the two 181L fixtures in its checkout. M03 writes `saved.data` in the working directory.

The LAMMPS build used `CMAKE_BUILD_TYPE=Release` and `BUILD_MPI=OFF`. Its enabled packages were `EXTRA-COMPUTE`, `EXTRA-FIX`, `EXTRA-PAIR`, `FEP`, `KSPACE`, `MC`, `MOLECULE` and `RIGID`. The soft Class II pair style is supplied by `FEP`. The protein fixtures are `src/gufe/tests/data/181l.pdb` and `src/gufe/tests/data/181l.cif` at the stated gufe commit.

For each package, run its **shared setup** followed by any one card in a fresh process, or concatenate all its Python blocks in order. The output markers identify the cards. The following shell settings reproduce the CPU configuration. Use `venv/bin/python` for the first four sections and `om/bin/python` for the last. The original runs used separate nonmultiplexed SSH connections for remote work. The host name is omitted for portability.

```sh
export CUDA_VISIBLE_DEVICES="" PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENMM_CPU_THREADS=1
mkdir -p home tmp cache
export HOME="$PWD/home" TMPDIR="$PWD/tmp" XDG_CACHE_HOME="$PWD/cache"
export lmp="$PWD/lammps/build/lmp"
```

**Decision rule.** Every M and NEG computation finished with exit code 0. The LAMMPS driver also checked the child return codes. The extra disconnected-graph check reports its expected rejection separately. The comparisons use analytic identities, independent SciPy solves, RDKit input properties and pure OpenMM systems. A discrepancy must exceed the observed numerical variation and follow from an identifiable operation in the code. The controls use absolute tolerances of 10⁻¹² for small floating-point observables or exact equality for discrete labels. Central differences are a separate check with finite step and cancellation error. The printed digits preserve the precision of the scripts.

For a single command that runs all five programs, save this report as `report_r7_lammps_fep.md` in that working directory and run the block below after the exports. It prints the actual output and compares each program with the embedded transcript. Platform-specific last digits, whitespace and package revisions can affect a byte comparison, so inspect numerical tolerances if it changes.

```sh
venv/bin/python - <<'PY'
from pathlib import Path
import re, subprocess
report=Path("report_r7_lammps_fep.md").read_text()
sections=re.split(r"^## ",report,flags=re.M)
for name in ("LAMMPS","cinnabar","gufe","deeptime","openmm-ml"):
    sec=next(s for s in sections if s.startswith(name+"\n"))
    def blocks(lang):
        return "".join(re.findall(r"^```"+lang+r"\n(.*?)^```$",sec,re.M|re.S))
    py="om/bin/python" if name=="openmm-ml" else "venv/bin/python"
    result=subprocess.run([py,"-"],input=blocks("python"),text=True,stdout=subprocess.PIPE,check=True)
    print(result.stdout,end="")
    print(name,"exit",result.returncode,"identical",result.stdout==blocks("text"))
PY
```

The replay on the tested builds returned exit code 0 and identical output for all five programs. For independent verification, these are the SHA-256 digests of each program’s UTF-8 standard output including its final newline. The digests exclude the replay helper’s own status lines.

| Program | Standard output SHA-256 |
|---|---|
| `L.py` | `dd9ec70c39b6eafa26553a800af4a2858248ead8687d8ed4625803562f8fd577` |
| `C.py` | `0dd78ffb3be0ce61d71599e2a56f6a6717b4dbc85cabf40bc66e86978aabfe05` |
| `G.py` | `af3b9f1ab4b6517163fab2c7fdf61955db6d6b4e739e31aae77bd34b6007e030` |
| `D.py` | `2a7d1fb707f931dc33dd82cdea1121c87234318d0591e539093951e90250c586` |
| `O.py` | `832aae2bffc6d8a465f5703942e61f674338b2db9f2e8a5a143e205f32a6f499` |

The packages appear below in the order of the table. Each section also includes its NEG control. Additional checks document coverage without increasing the discrepancy count.

## LAMMPS

The pair probes use a 36 Å cubic box, a fixed configuration and the x force on atom 2. Define $D(r,\lambda)=0.5(1-\lambda)^2+(r/\sigma)^6$ and $U_{12-6}=4\epsilon\lambda^2(D^{-2}-D^{-1})$. The force estimate is $[U(r-h)-U(r+h)]/(2h)$ with $h=10^{-5}$ Å unless specified. `run 0` isolates the force calculation from integration error. The geometry check uses a separate triclinic cell.

### Shared setup · `L.py`

```python
import math, os, subprocess
def run(cmd,n=2):
    p=subprocess.run([os.environ["lmp"],"-log","none"],input=cmd,text=True,capture_output=True)
    if p.returncode:
        raise RuntimeError(p.stdout[-900:]+p.stderr[-200:])
    rows=[list(map(float,w[1:])) for w in map(str.split,p.stdout.splitlines())
          if len(w)==n+1 and w[0].isdigit() and w[1][0] in "+-.0123456789"]
    assert rows
    return rows
def emit(*v):
    print(*(f"{a:.15g}" if isinstance(a,float) else a for a in v))
def diff(fun,r,h=1e-5):
    return (fun(r-h)-fun(r+h))/(2*h)
def setup(r,units="real",bonds=False):
    extra=" bond/types 1 extra/bond/per/atom 3 extra/special/per/atom 6" if bonds else ""
    return f"""units {units}
atom_style full
atom_modify map array
region cell block 0 36 0 36 0 36
create_box 2 cell{extra}
mass * 12.011
create_atoms 1 single 10 10 10
create_atoms 2 single {10+r} 10 10
"""
def thermo(extra=""):
    return f"""group end id 2
compute F end reduce sum fx
fix int all nve
thermo_style custom step pe c_F {extra}
thermo_modify norm no format float %.16g
run 0
"""
def lj(r,l):
    d=.5*(1-l)**2+(r/3.5)**6
    return 4*.15*l**2*(d**-2-d**-1)
```

<a id="m01"></a>

### M01 · The outer r-RESPA step loses the 1–4 multiplier

A four-site chain has noninteracting bonds and only one nonzero LJ contact after the 1–2 and 1–3 exclusions. Atom 2 is uncharged. Its 3.9 Å contact with atom 1 lies beyond the outer edge of the 3.2–3.7 Å switching interval. The expected force is $-\tfrac12 U'_{12-6}(3.9,0.8)$. Both integrators report the same energy. Only r-RESPA delivers twice the gradient. Columns are energy, applied force and central differences at $10^{-4}$ and $10^{-5}$ Å.

**Cause and correction.** `FEP/pair_lj_cut_coul_long_soft.cpp:434,473–486` reads the special factor but applies `fpair = forcecoul + forcelj`. The energy at lines 505–507 and virial calculation at line 528 use the factor. Apply `forcecoul + factor_lj*forcelj` before updating atom forces, as in the Verlet path at line 161.

```python
# %% M01
print("::M01")
def chain(r,style):
    return run(setup(r,bonds=True)+f"""create_atoms 1 single 11.3 10.8 10
create_atoms 1 single 12.8 10.6 10
bond_style zero
bond_coeff 1
create_bonds single/bond 1 1 3
create_bonds single/bond 1 3 4
create_bonds single/bond 1 4 2
special_bonds lj/coul 0 0 0.5
set atom 3 charge 0.15
set atom 4 charge -0.15
pair_style lj/cut/coul/long/soft 2 0.5 10 10
pair_coeff * * 0.15 3.5 0.8
kspace_style ewald 1e-7
run_style {style}
"""+thermo())[0]
for s in ["verlet","respa 2 2 bond 1 inner 1 3.2 3.7 outer 2 kspace 2"]:
    emit(s.split()[0],*chain(3.9,s),*[diff(lambda r:chain(r,s)[0],3.9,h) for h in (1e-4,1e-5)])
emit("half LJ",.5*diff(lambda r:lj(r,.8),3.9))
```

```text
::M01
verlet -0.886697499024593 0.005144502299022 0.00514450442690162 0.00514450232413921
respa -0.886697499024593 0.010289004598044 0.00514450442690162 0.00514450232413921
half LJ 0.00514450231997587
```

<a id="m02"></a>

### M02 · The intermediate Hamiltonian depends on the Ewald split

At fixed $r=3.4$ Å both the ion charges $(+\lambda,-\lambda)$ and the activation parameter follow the same alchemical path. Change only $g$ from 0.36 to 0.48 Å⁻¹. For a consistent decomposition the real and reciprocal changes cancel within truncation error. At full coupling the energy change is about $4\times10^{-6}$. At half coupling the change exceeds one kcal mol⁻¹. The finite differences show that forces can follow the energy at each fixed split while the split itself changes that energy.

**Cause and correction.** Write $Q=332.06371q_iq_j$ and $d=\sqrt{r^2+10(1-\lambda)^2}$. `FEP/pair_lj_cut_coul_long_soft.cpp:134–151,174–175,699–702` uses $Q\lambda^2\operatorname{erfc}(gr)/d$. The ordinary reciprocal term in `KSPACE/ewald.cpp:476–481,796` supplies the unsoftened complement. For this isolated near pair the residual change is

$$
\Delta U=Q[\operatorname{erf}(g_2r)-\operatorname{erf}(g_1r)]
\left(\frac1r-\frac{\lambda^2}{d}\right),\qquad
\Delta F=-\partial_r\Delta U .
$$

The predicted residual matches the observation to about $1.4\times10^{-6}$. For the target softened short-range pair with ordinary reciprocal charges, use $Q[\lambda^2/d-\operatorname{erf}(gr)/r]$ inside the real-space correction and differentiate it consistently. Specify a split-independent cutoff treatment for the difference from the ordinary Coulomb potential. Apply the same convention in special-pair and single-pair paths.

```python
# %% M02
print("::M02")
def ion(r,g,l):
    return run(setup(r)+f"""set atom 1 charge {l}
set atom 2 charge {-l}
pair_style lj/cut/coul/long/soft 2 0.5 10 13
pair_coeff * * 0.15 3.5 {l}
kspace_style ewald 1e-9
kspace_modify gewald {g}
"""+thermo())[0]
for l in [.5,1.]:
    a,b=[ion(3.4,g,l) for g in (.36,.48)]
    def residual(r):
        return (-332.06371*l*l*(math.erf(.48*r)-math.erf(.36*r))
                *(1/r-l**2/math.sqrt(r*r+10*(1-l)**2)))
    emit(l,"U,F at both splits",*a,*b)
    emit("delta",b[0]-a[0],b[1]-a[1],"ideal",0,0,"residual",residual(3.4),diff(residual,3.4))
    emit("FD within splits",*[diff(lambda r:ion(r,g,l)[0],3.4) for g in (.36,.48)])
```

```text
::M02
0.5 U,F at both splits -22.8788170268174 -4.69733234235288 -24.0580266999467 -6.06387791791651
delta -1.17920967312931 -1.36654557556363 ideal 0 0 residual -1.17920828715205 -1.36654444991002
FD within splits -4.69733371843972 -6.06387631947314
1 U,F at both splits -97.7047611712293 -26.8825110983665 -97.7047650902568 -26.8825122415523
delta -3.91902750607187e-06 -1.1431858126798e-06 ideal 0 0 residual -0 0
FD within splits -26.882535422601 -26.8824840013337
```

<a id="m03"></a>

### M03 · A PairIJ data round trip loses the Coulomb cutoff

Two opposite charges lie at 9 Å between an 8 Å LJ cutoff and a 12 Å electrostatic cutoff. The original and reloaded input specify the same global cutoffs. Each row gives the state index (0 before writing, 1 after reading), total energy, force, `group/group` energy and force, then the numerical derivative. The reference is $U=Q\lambda^2/\sqrt{r^2+0.4}$ and $F=Q\lambda^2r/(r^2+0.4)^{3/2}$, with $Q=-332.06371/4$. After reload both paths consistently describe the wrong cutoff.

**Cause and correction.** `FEP/pair_lj_class2_coul_cut_soft.cpp:480–485` writes only `cut_lj`. With one optional cutoff, lines 258–261 replace **both** cutoffs with that value. The tests at lines 121–126 and 498–502 therefore reject the contact. Write `cut_coul[i][j]` as the second optional value and test the interval between unequal cutoffs. This finding concerns the text data format with `pair ij`.

```python
# %% M03
print("::M03")
def reload_pair(r):
    style="pair_style lj/class2/coul/cut/soft 2 0.5 10 8 12\n"
    readout=thermo("c_gg c_gg[1]").replace("compute F","group other id 1\ncompute gg end group/group other\ncompute F")
    return run(setup(r)+"set atom 1 charge .5\nset atom 2 charge -.5\n"+style+
               "pair_coeff * * .15 3.5 .8 8 12\n"+readout+
               "write_data saved.data pair ij\nclear\nunits real\natom_style full\n"
               +style+"read_data saved.data\n"+readout,4)
for i,row in enumerate(reload_pair(9.)):
    emit(i,*row,"FD",diff(lambda r:reload_pair(r)[i][0],9.))
z=-332.06371*.25*.8**2
emit("ref",z/math.sqrt(81.4),z*9/81.4**1.5)
print("PairIJ",next(x.strip() for x in open("saved.data") if x.startswith("1 2 ")))
```

```text
::M03
0 -5.88883242430463 -0.651099408092649 -5.88883242430463 -0.651099408092649 FD -0.651099408033318
1 0 0 0 0 FD 0
ref -5.88883242430463 -0.651099408092649
PairIJ 1 2 0.15 3.5 0.8 8
```

<a id="neg-1"></a>

### NEG-1 · The direct FEP estimator matches soft LJ theory

For $\lambda=0.6\to0.7$, use $\Delta U=U(0.7)-U(0.6)$ and $w=\exp[-\Delta U/(k_BT)]$. The derivative gives $F=24\epsilon\lambda^2r^5(2D^{-3}-D^{-2})/\sigma^6$. The rows compare $U,F,\Delta U,w$. Force differs from the analytic expression by roughly $3.2\times10^{-17}$. The finite-difference check has the expected larger error. See `FEP/pair_lj_cut_soft.cpp:123–140`, `FEP/compute_fep.cpp:338–344` and `update.cpp:155`. This is a single-snapshot weight, before ensemble averaging.

```python
# %% NEG-1
print("::NEG-1")
def perturb(r):
    return run(setup(r)+"""pair_style lj/cut/soft 2.0 0.5 10
pair_coeff * * 0.15 3.5 0.6
variable dl equal 0.1
compute D all fep 300 pair lj/cut/soft lambda 1 2 v_dl
"""+thermo("c_D[1] c_D[2]"),4)[0]
r=3.9
d=.5*.4**2+(r/3.5)**6
f=24*.15*.6**2*r**5/3.5**6*(2/d**3-1/d**2)
du=lj(r,.7)-lj(r,.6)
emit("LMP",*perturb(r))
emit("ref",lj(r,.6),f,du,math.exp(-du/(300*.0019872067)))
emit("FD",diff(lambda r:perturb(r)[0],r))
```

```text
::NEG-1
LMP -0.0539995376722326 0.000468032154461915 -0.0194685315168313 1.03319551812595
ref -0.0539995376722326 0.000468032154461947 -0.0194685315168313 1.03319551812595
FD 0.000468032174821831
```

<a id="l-check"></a>

### L-check · Shift, tail, adaptation and unit conversion

`fix adapt/fep` changes the cross coefficient from 0.7 to 0.6 and `compute fep` perturbs it back by 0.1. The first two pairs of rows contain $U,F,E_\mathrm{tail},\Delta U$ and a force difference check. The shifted reference subtracts $U_{9-6}(9)$ from $U_{9-6}(4)$ for $U_{9-6}=\epsilon\lambda^2(2D^{-3/2}-3D^{-1})$. For the tail, integrate $2\pi r^2\epsilon\lambda^2[2(\sigma/r)^9-3(\sigma/r)^6]/V$ beyond the cutoff for each ordered type pair. This checks the implemented asymptotic approximation in `FEP/pair_lj_class2_coul_cut_soft.cpp:353–361`, with two self-type and two cross-type terms. Its physical accuracy for a dense fluid is outside this test. See also `FEP/fix_adapt_fep.cpp:520` and `pair.cpp:355–368`.

The final rows compare the same LJ interaction in `real` and `metal` units, converting the latter with the LAMMPS factor 23.060549 kcal mol⁻¹ per eV from `utils.cpp:2240–2242`. Both use Å.

```python
# %% L-check
print("::L-check")
def c2(r,mode,l=.7):
    return run(setup(r)+f"""pair_style lj/class2/coul/cut/soft 2 .5 10 9
pair_coeff * * .15 3.5 .7
pair_modify {mode} yes
variable new equal {l}
fix ramp all adapt/fep 1 pair lj/class2/coul/cut/soft lambda 1 2 v_new
variable dl equal .1
compute D all fep 300 pair lj/class2/coul/cut/soft lambda 1 2 v_dl tail {"yes" if mode=="tail" else "no"}
"""+thermo("etail c_D[1]"),4)[0]
def u96(r,l):
    d=.5*(1-l)**2+(r/3.5)**6
    return .15*l**2*(2*d**-1.5-3/d)
def tail(l):
    return 2*math.pi*.15*l*l*3.5**6*(3.5**3-3*9**3)/(3*9**6*36**3)
for mode in ["shift","tail"]:
    def E(l):
        return u96(4,l)+(-u96(9,l) if mode=="shift" else 2*(tail(.7)+tail(l)))
    emit(mode,*c2(4,mode,.6),"FD",diff(lambda x:c2(x,mode,.6)[0],4))
    emit("ref",E(.6),diff(lambda x:u96(x,.6),4),0 if mode=="shift" else E(.6)-u96(4,.6),E(.7)-E(.6))
for units,scale in [("real",1.),("metal",23.060549)]:
    v=run(setup(3.9,units)+f"pair_style lj/cut/soft 2 .5 10\npair_coeff * * {.15/scale} 3.5 .6\n"+thermo())[0]
    emit(units,*[a*scale for a in v])
```

```text
::L-check
shift -0.0388490798832487 -0.0347356336241159 0 -0.0145277546166299 FD -0.0347356336204835
ref -0.0388490798832487 -0.0347356336229121 0 -0.0145277546166299
tail -0.0394722216465423 -0.0347356336241159 -8.48974413971556e-05 -0.0147351918071512 FD -0.0347356336204835
ref -0.0394722216465423 -0.0347356336229121 -8.48974413971554e-05 -0.0147351918071512
real -0.0539995376722326 0.000468032154461915
metal -0.0539995376722326 0.000468032154461915
```

<a id="l-geom"></a>

### L-geom · Triclinic images, structural statistics and SHAKE

Unwrapping the second site by $(4,20,0)$ yields a 1.5 Å dimer of equal masses. The shell $[1,2)$ Å has one neighbour per atom, giving $g=V/[4\pi(2^3-1^3)/3]$ with the finite-population normalization. A 2 Å translation gives MSD 4 Å² and leaves $R_g=0.75$ Å. A separate 20-step run adds the bond, an initial relative velocity and SHAKE. The largest bond residual is measured as $|2R_g-1.5|$. See `compute_rdf.cpp:402–414`, `compute_msd.cpp:250` `compute_gyration.cpp:61` and `RIGID/fix_shake.cpp:819–820`.

```python
# %% L-geom
print("::L-geom")
geo="""units real
atom_style full
region cell prism 0 20 0 20 0 20 4 2 3
create_box 1 cell bond/types 1 extra/bond/per/atom 2 extra/special/per/atom 4
mass 1 12
create_atoms 1 single 10 20.75 10
create_atoms 1 single 6 2.25 10
set atom 2 image 0 1 0
pair_style zero 8
pair_coeff * *
"""
rows=run(geo+"""compute R all rdf 8
compute M all msd
compute G all gyration
fix I all nve
thermo_style custom step c_R[2][2] c_R[2][3] c_M[4] c_G
thermo_modify format float %.16g
run 0
displace_atoms all move 0 2 0 units box
run 0
""",4)
assert len(rows)==2 and rows[0][1]==1
for row in rows: emit("g CN MSD Rg",*row)
emit("g ref",8000/(4*math.pi*7/3))
rows=run(geo+"""bond_style harmonic
bond_coeff 1 300 1.5
create_bonds single/bond 1 1 2
group b id 2
velocity b set .002 .001 0 units box
fix I all nve
fix Q all shake 1e-12 100 0 b 1
compute G all gyration
thermo_style custom step c_G
thermo_modify format float %.16g
thermo 1
run 20
""",1)
assert len(rows)==21
emit("SHAKE max |2Rg-1.5|",max(abs(2*r[0]-1.5) for r in rows))
```

```text
::L-geom
g CN MSD Rg 272.837045300392 1 2.52435489670724e-29 0.749999999999996
g CN MSD Rg 272.837045300392 1 4.00000000000001 0.749999999999996
g ref 272.837045300392
SHAKE max |2Rg-1.5| 4.66293670342566e-15
```

## cinnabar

Use the directed convention $\Delta\Delta G_{ij}=G_j-G_i$. Each row of the incidence matrix $B$ contains −1 at the origin and +1 at the destination. Unless stated otherwise the standard errors describe independent measurements. The rows of $B$ follow the edge list and its columns use the order Ph, Me, F. All random resampling is seeded.

### Shared setup · `C.py`

```python
import numpy as np, networkx as nx
from scipy import stats as ss, linalg as la
from cinnabar import FEMap, unit, stats
from cinnabar.estimators import MLEEstimator
from cinnabar.compare import compare_and_rank_results
u,kj=unit.kilocalorie_per_mole,unit.kilojoule_per_mole
np.set_printoptions(precision=15)
y=np.array([-8.,-7.,-9.,-10.,-8.5,-7.5,-9.5,-6.5])
p=y+np.array([.25,.5,-.25,-.5,.25,.75,-.5,-.25])
labels=["Ph","Me","F"]
edges=[("Ph","Me",.8),("Me","F",-.3),("F","Ph",-.5)]
B=np.array([[-1,1,0],[0,-1,1],[1,0,-1.]])
def estimates(f):
    d=f.get_absolute_dataframe()
    return d[d.source=="MLE"].set_index("label").loc[labels,"DG (kcal/mol)"].to_numpy()
```

<a id="m04"></a>

### M04 · Strict bootstrap tails give significance to exact ties

Eight paired ligands are compared under two model labels. First, every prediction is identical. Next, one prediction moves by 0.25 kcal mol⁻¹. With exactly one nonzero paired difference, every one of the $2^8$ label swaps gives the same absolute mean difference. Thus the exact two-sided randomization probability is 1 in both cases. Both bootstrap intervals for the difference include zero. In the first comparison the library assigns separate ranking groups `a` and `b` even though every resampled difference is zero.

**Cause and correction.** `compare.py:145–164,186–201` computes $p=2\min\{\Pr(D<0),\Pr(D>0)\}$ and calls significance when $p<\alpha$. The mass at zero disappears from both tails. Use a tie-inclusive paired randomization test when exchangeability is justified, or cap $2\min\{\Pr(D\le0),\Pr(D\ge0)\}$ at 1 for the bootstrap tail convention. An exact tie must never generate a superiority claim.

```python
# %% M04
print("::M04")
f=FEMap()
for i,(v,w) in enumerate(zip(y,p)):
    f.add_experimental_measurement(str(i),v*u,.1*u)
    for s in ["A","B"]:
        f.add_absolute_calculation(str(i),w*u,.2*u,source=s)
np.random.seed(712)
a,b=compare_and_rank_results(f,prediction_type="nodewise",metrics_to_compute=["MUE"],num_bootstraps=1000)
print(a.to_string(index=False))
print(b.to_string(index=False))
from itertools import product
err=abs(p-y)
def swap_p(pred):
    delta=err-abs(pred-y)
    perm=np.array(list(product([-1,1],repeat=len(y))))@delta
    return np.mean(abs(perm)>=abs(delta.sum()))
print("MUE, exact swap p",err.mean(),swap_p(p))
f=FEMap()
p2=p.copy()
p2[0]+=.25
for i,(v,w,z) in enumerate(zip(y,p,p2)):
    f.add_experimental_measurement(str(i),v*u,.1*u)
    for s,w0 in [("A",w),("B",z)]:
        f.add_absolute_calculation(str(i),w0*u,.2*u,source=s)
np.random.seed(712)
print(compare_and_rank_results(f,prediction_type="nodewise",metrics_to_compute=["MUE"],
                               num_bootstraps=1000)[1].to_string(index=False))
print("one revised prediction, exact p",swap_p(p2))
```

```text
::M04
Model     MUE  MUE_CI_Lower  MUE_CI_Upper CLD
    A 0.40625       0.28125       0.53125   a
    B 0.40625       0.28125       0.53125   b
Model 1 Model 2  Diff in MUE  CI Lower  CI Upper  p-value  significant
      A       B          0.0       0.0       0.0      0.0         True
MUE, exact swap p 0.40625 1.0
Model 1 Model 2  Diff in MUE  CI Lower  CI Upper  p-value  significant
      A       B     -0.03125  -0.09375       0.0      0.0         True
one revised prediction, exact p 1.0
```

<a id="m05"></a>

### M05 · Repeated transformations change cycle closure with row order

The directed triangle has two independent Ph → Me estimates of equal precision, 0.8 and 2.0. Retaining individual measurements yields closures 0 and 1.2 in either order. Under inverse-variance pooling, $\bar d=1.4$ and $\mathrm{Var}(\bar d)=0.02$. Thus $|1.4-0.3-0.5|=0.6$ and the normalized error is $0.6/\sqrt{0.02+0.04+0.04}=1.8973665961$. The invariance test holds under either convention. The output columns give replicate order, cycle count, absolute closure and normalized closure.

**Cause and correction.** `femap.py:991–998` creates two dictionaries keyed only by the ordered ligand pair. The last replicate overwrites its predecessor. Lines 1012–1027 sum the surviving values and variances. Retain replicate IDs or combine independent aligned edges with $w_i=1/s_i^2$, $\bar d=\sum w_id_i/\sum w_i$, and $s^2=1/\sum w_i$. Correlated repeats would require their covariance.

```python
# %% M05
print("::M05")
for vals in [(.8,2.),(2.,.8)]:
    f=FEMap()
    for a,b,v in [("Ph","Me",z) for z in vals]+edges[1:]:
        f.add_relative_calculation(a,b,v*u,.2*u,source="RBFE")
    c=f.get_cycle_closure_dataframe()
    print(vals,len(c),c["cc (kcal/mol)"].iloc[0],c.cc_unc_normalized.iloc[0])
    e=abs(np.mean(vals)-.8)
    print("replicates",abs(np.array(vals)-.8),"pooled",e,e/np.sqrt(.2**2*(.5+1+1)))
```

```text
::M05
(0.8, 2.0) 1 1.2 3.464101615137754
replicates [0.  1.2] pooled 0.5999999999999999 1.897366596101027
(2.0, 0.8) 1 5.551115123125783e-17 1.6024689053196363e-16
replicates [1.2 0. ] pooled 0.5999999999999999 1.897366596101027
```

<a id="m06"></a>

### M06 · The FEMap estimator drops computational absolute anchors

This is a **mixed-input workflow**. The same computational source supplies three relative binding free energies (RBFE) and two absolute binding free energies (ABFE). The target is the joint Gaussian maximum-likelihood estimate. With $A$ containing the three incidence rows and two anchor rows, minimize $\|\mathrm{diag}(1/s)(AG-y)\|_2^2$. SciPy and the explicitly anchored `MLEEstimator.mle` agree. The high-level `generate_absolute_values` result matches the relative-only control below. Its Me − Ph contrast is too large by 0.342857 kcal mol⁻¹. A change of energy zero cannot explain a contrast error.

**Cause and correction.** `estimators.py:241–263` accepts computational absolute measurements in the estimator input. Lines 413–416 skip reference-state edges and line 263 omits a node label. The absolute observations remain in the original map, but have zero weight in the generated MLE rows. Pass the computational anchors through to the node restraints at lines 345–350, adding $1/s_i^2$ to the diagonal and $y_i/s_i^2$ to the right-hand side, or explicitly reject mixed inputs for a relative-only fit. The relative solver itself passes NEG-2. No experimental labels were used to train this estimate.

```python
# %% M06
print("::M06")
f=FEMap()
g=nx.DiGraph()
g.add_nodes_from(labels)
for a,b,v in edges:
    f.add_relative_calculation(a,b,v*u,.2*u,source="FF")
    g.add_edge(a,b,f_ij=v,f_dij=.2)
for a,v in [("Ph",-9.5),("Me",-9.3)]:
    f.add_absolute_calculation(a,v*u,.1*u,source="FF")
    g.nodes[a].update(f_i=v,f_di=.1)
f.generate_absolute_values()
A=np.vstack((B,np.eye(3)[:2]))
s=np.array([.2,.2,.2,.1,.1])
ref=la.lstsq(A/s[:,None],np.array([.8,-.3,-.5,-9.5,-9.3])/s)[0]
for tag,x in [("map",estimates(f)),("explicit",MLEEstimator.mle(g,node_data_label="f_i")[0]),("SciPy",ref)]:
    print(tag,x,"Me-Ph",x[1]-x[0])
```

```text
::M06
map [-0.433333333333333  0.366666666666667  0.066666666666667] Me-Ph 0.8000000000000002
explicit [-9.62857142857143  -9.171428571428573 -9.300000000000004] Me-Ph 0.4571428571428573
SciPy [-9.62857142857143  -9.171428571428574 -9.300000000000002] Me-Ph 0.4571428571428555
```

<a id="neg-2"></a>

### NEG-2 · Relative estimates, edge reversal and covariance agree

Convert every edge from kJ mol⁻¹ with 4.184 kJ per kcal. Solve the minimum-norm relative system and repeat with every edge reversed and negated. Both give the same zero-mean vector. For $C=(B^\top B/0.2^2)^+$ the uncertainty of an edge contrast $b$ is $\sqrt{b^\top Cb}=0.2\sqrt{2/3}$. It includes the off-diagonal covariance. The maximum deviation from SciPy is $1.11\times10^{-16}$ kcal mol⁻¹. See `measurements.py:145–146`, `estimators.py:367–377` and `femap.py:618–639`.

```python
# %% NEG-2
print("::NEG-2")
for sign in [1,-1]:
    f=FEMap()
    for a,b,v in edges:
        if sign<0: a,b=b,a
        f.add_relative_calculation(a,b,sign*v*4.184*kj,.2*u,source="FF")
    print("closure",f.get_cycle_closure_dataframe()["cc (kcal/mol)"].iloc[0])
    f.generate_absolute_values()
    x=estimates(f)
    ref=la.lstsq(B/.2,np.array([.8,-.3,-.5])/.2)[0]
    cov=la.pinvh(B.T@B/.2**2)
    d=f.get_all_to_all_relative_dataframe(symmetrical=False)
    row=d[(d.labelA=="Me")&(d.labelB=="Ph")].iloc[0]
    print("map",x,"SciPy",ref,"max err",max(abs(x-ref)))
    print("Me->Ph, SD",row["DDG (kcal/mol)"],row["uncertainty (kcal/mol)"],
          "ref",ref[0]-ref[1],np.sqrt(B[0]@cov@B[0]))
    assert np.allclose(x,ref,atol=1e-14,rtol=0)
```

```text
::NEG-2
closure 5.551115123125783e-17
map [-0.433333333333333  0.366666666666667  0.066666666666667] SciPy [-0.433333333333333  0.366666666666667  0.066666666666667] max err 9.71445146547012e-17
Me->Ph, SD -0.8000000000000002 0.16329931618554525 ref -0.8000000000000002 0.16329931618554525
closure 0.0
map [-0.433333333333333  0.366666666666667  0.066666666666667] SciPy [-0.433333333333333  0.366666666666667  0.066666666666667] max err 1.1102230246251565e-16
Me->Ph, SD -0.8 0.16329931618554525 ref -0.8000000000000002 0.16329931618554525
```

<a id="c-check"></a>

### C-check · Prediction metrics, paired confidence interval and connectivity

Compare RMSE, mean unsigned error, squared Pearson correlation and Kendall τ-b with NumPy or SciPy. An independent index matrix recreates the 1,000 paired resamples for the percentile interval. `stats.py:258–267` maps the name `rho` to Pearson's correlation. Spearman's ρ is therefore evaluated by passing midranks to that function and comparing with `scipy.stats.spearmanr`. This tests the rank identity. There is no separate Spearman option in this registry. The final negative-input check confirms that two disconnected components trigger a documented exception before estimation. This rejection is excluded from the M and NEG counts.

```python
# %% C-check
print("::C-check")
for key,ref in [("RMSE",np.sqrt(np.mean((p-y)**2))),("MUE",np.mean(abs(p-y))),
                ("R2",ss.pearsonr(y,p).statistic**2),("KTAU",ss.kendalltau(y,p).statistic)]:
    np.random.seed(712)
    z=stats.bootstrap_statistic(y,p,statistic=key,nbootstrap=1000)
    print(key,z["mle"],ref)
    if key=="MUE":
        ix=np.random.RandomState(712).randint(8,size=(1000,8))
        print("95% CI",z["low"],z["high"],np.quantile(abs(p-y)[ix].mean(axis=1),[.025,.975]))
print("rho on ranks",stats.calculate_pearson_r(ss.rankdata(y),ss.rankdata(p)),ss.spearmanr(y,p).statistic)
f=FEMap()
for a,b in [("A","B"),("C","D")]:
    f.add_relative_calculation(a,b,.5*u,.2*u,source="FF")
print("connected",f.check_weakly_connected())
try: f.generate_absolute_values()
except ValueError as e: print(type(e).__name__,e)
else: raise AssertionError("disconnected graph accepted")
```

```text
::C-check
RMSE 0.4419417382415922 0.4419417382415922
MUE 0.40625 0.40625
95% CI 0.28125 0.53125 [0.28125 0.53125]
R2 0.9415914035203375 0.9415914035203375
KTAU 0.9092412093166349 0.9092412093166349
rho on ranks 0.9581010095306071 0.9581010095306072
connected False
ValueError Computational results for source 'FF' are not fully connected
```

## gufe

Inputs are explicit-hydrogen RDKit molecules with deterministic conformers. `fresh` requires the old component to be garbage-collected before reading JSON, since `tokenization.py:77–78,1065` interns live objects by key. This makes the reconstruction path observable. Atom indices and formal charges are integers. Coordinate changes are reported in Å.

### Shared setup · `G.py`

```python
import gc,io,weakref, numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
from openmm.app import PDBFile
from gufe import SmallMoleculeComponent as S, ProteinComponent as P
def embed(m):
    m=Chem.AddHs(m,addResidueInfo=bool(m.GetAtomWithIdx(0).GetPDBResidueInfo()))
    status=AllChem.EmbedMolecule(m,randomSeed=715)
    assert status==0
    return m
def fresh(cls,m):
    obj=cls.from_rdkit(m)
    s=obj.to_json()
    w=weakref.ref(obj)
    del obj
    gc.collect()
    assert w() is None
    return cls.from_json(content=s).to_rdkit()
def stereo(m):
    return (Chem.MolToSmiles(Chem.RemoveHs(m)),[(str(b.GetStereo()),list(b.GetStereoAtoms())) for b in m.GetBonds() if int(b.GetStereo())!=0])
from gufe import LigandAtomMapping
def mol(sm): return embed(Chem.MolFromSmiles(sm))
```

<a id="m07"></a>

### M07 · Two alkene geometries become indistinguishable in isomeric SMILES

Trans and cis cinnamic acid each enter with two stereo-defining neighbours at indices 1 and 5. The fresh JSON round trip preserves the E or Z enumeration and all coordinates but returns an empty neighbourhood for that bond. Both isomeric SMILES lose their slash notation. RDKit's normal stereo cleanup then removes the incomplete descriptor. The count of usable assignments falls from two to zero. This result concerns the reconstructed graph. The coordinates can still contain geometric information. The invariant is $N_{\rm stereo}^{\rm out}=N_{\rm stereo}^{\rm in}$ after applying the same cleanup to each graph.

**Cause and correction.** `components/smallmoleculecomponent.py:278–288` stores the bond endpoints, type, stereo enum and properties. Lines 344–352 call `SetStereo` without restoring `GetStereoAtoms()` or bond directions. Serialize the two defining indices and relevant directional flags. Once all bonds exist, restore the indices with `SetStereoAtoms`, then set the stereo type and reconstruct directional notation. Require invariance after a clean re-assignment.

**Restoration check.** In a separate run, the two original input keys were distinct. For each reconstructed double bond, copying the ordered neighbours from the input with `SetStereoAtoms(*bond.GetStereoAtoms())`, restoring the enum, calling `Chem.SetDoubleBondNeighborDirections` and repeating the cleanup recovered the original E and Z SMILES in both cases. This check used a copy of the reconstructed molecule.

```python
# %% M07
print("::M07")
for sm in ["O=C(O)/C=C/c1ccccc1",r"O=C(O)/C=C\c1ccccc1"]:
    m=mol(sm)
    n=fresh(S,m)
    print("before",stereo(m),"after",stereo(n))
    Chem.AssignStereochemistry(n,cleanIt=True,force=True)
    print("clean",stereo(n),"max dx",np.max(abs(m.GetConformer().GetPositions()-n.GetConformer().GetPositions())))
```

```text
::M07
before ('O=C(O)/C=C/c1ccccc1', [('STEREOE', [1, 5])]) after ('O=C(O)C=Cc1ccccc1', [('STEREOE', [])])
clean ('O=C(O)C=Cc1ccccc1', []) max dx 0.0
before ('O=C(O)/C=C\\c1ccccc1', [('STEREOZ', [1, 5])]) after ('O=C(O)C=Cc1ccccc1', [('STEREOZ', [])])
clean ('O=C(O)C=Cc1ccccc1', []) max dx 0.0
```

<a id="m08"></a>

### M08 · Protein serialization conflates peptide isotopologues

Only the isotope of atom 1 changes between the two Ala–Gly molecules. RDKit computes the reference from the labelled input. Conservation of composition requires $M_\mathrm{out}-M_\mathrm{in}=0$. The observed change is −1.00335484 Da, precisely the loss of the ¹³C substitution at the displayed precision. The tagged stereocentre also disappears on reconstruction. With both components alive, the labelled object resolves to the unlabelled instance.

**Cause and correction.** In `components/proteincomponent.py:619–635` the serialized atom tuple omits isotope and chiral tag. Lines 375–385 rebuild the residue attributes and charge without either property. The serialized representation also determines component identity. Store and restore both properties in the protein schema, using the small-molecule tuple as a model. Include the added fields in key generation and version the representation for existing records.

```python
# %% M08
print("::M08")
m=embed(Chem.MolFromSequence("AG"))
q=Chem.Mol(m)
q.GetAtomWithIdx(1).SetIsotope(13)
for x in [m,q,fresh(P,q)]:
    x.UpdatePropertyCache()
    print("mass, isotopes, tagged centers",rdMolDescriptors.CalcExactMolWt(x),
          [a.GetIsotope() for a in x.GetAtoms() if a.GetIsotope()],
          sum(int(a.GetChiralTag())!=0 for a in x.GetAtoms()))
a,b=P.from_rdkit(m),P.from_rdkit(q)
print("equal key, equal, same instance",a.key==b.key,a==b,a is b)
```

```text
::M08
mass, isotopes, tagged centers 146.06914218 [] 1
mass, isotopes, tagged centers 147.07249702 [13] 1
mass, isotopes, tagged centers 146.06914218 [] 0
equal key, equal, same instance True True True
```

<a id="m09"></a>

### M09 · A standard PDB metal charge is replaced by an atom-name default

The last two columns of the Fe record distinguish `2+` from `3+`. The independent OpenMM reader recognizes both. gufe gives both records the same key and +3 e. Appending the same Fe(II) record to the supplied 181L protein reproduces the +1 e charge error. The augmented file is a controlled import fixture, with no assumption about a native iron-binding site. For the unbonded ion the expected increment is $Q_{\rm augmented}-Q_{\rm original}=q_{\rm Fe}$, independent of the protein charge.

**Cause and correction.** `vendor/pdb_file/pdbstructure.py:843–849` tries to parse the suffix-signed field with `int`. `vendor/pdb_file/pdbfile.py:225` creates an atom without the formal charge. For zero connectivity, `components/proteincomponent.py:86–87,295–315` assigns $q=\mathrm{ions\_dict}[\mathrm{FE}]=+3$. Parse digit and sign in PDB order, forward explicit formal charges to the component and reserve the lookup for absent values.

```python
# %% M09
print("::M09")
pdb='''HETATM    1 FE    FE A   1       2.000   1.000   1.000  1.00  0.00          FE2+
HETATM    2  O   HOH A   2       4.100   1.000   1.000  1.00  0.00           O  
HETATM    3  H1  HOH A   2       4.685   1.757   1.000  1.00  0.00           H  
HETATM    4  H2  HOH A   2       4.685   0.243   1.000  1.00  0.00           H  
END
'''
iron=[]
for c in ["2+","3+"]:
    data=pdb.replace("2+",c)
    t=PDBFile(io.StringIO(data)).topology
    g=P.from_pdb_file(io.StringIO(data))
    iron.append(g)
    print(c,"OpenMM Fe, gufe Fe, total",list(t.atoms())[0].formalCharge,
          g.to_rdkit().GetAtomWithIdx(0).GetFormalCharge(),g.total_charge)
print("same key",iron[0].key==iron[1].key)
base=open("gufe/src/gufe/tests/data/181l.pdb").read()
extra=pdb.splitlines()[0].replace("    1 FE    FE A"," 9000 FE    FE Z")
aug=base.replace("CONECT",extra+"\nCONECT",1)
prot=P.from_pdb_file(io.StringIO(base))
complex_=P.from_pdb_file(io.StringIO(aug))
print("181L plus Fe, ref and observed increment",
      list(PDBFile(io.StringIO(aug)).topology.atoms())[-1].formalCharge,
      complex_.total_charge-prot.total_charge)
```

```text
::M09
2+ OpenMM Fe, gufe Fe, total 2 3 3
3+ OpenMM Fe, gufe Fe, total 3 3 3
same key True
181L plus Fe, ref and observed increment 2 3
```

<a id="neg-3"></a>

### NEG-3 · Both tetrahedral configurations retain isotope, charge and coordinates

The two ¹³C-labelled lactate anions retain opposite tetrahedral labels, charge −1 e, isotope 13 and identical Cartesian coordinates. The maximum absolute coordinate error is zero in both cases. The independent comparators are the original RDKit isomeric SMILES and atom properties. `components/smallmoleculecomponent.py:265–272,325–330` persists and restores these atom fields.

```python
# %% NEG-3
print("::NEG-3")
for tag in ["@","@@"]:
    m=mol("[13CH3][C"+tag+"H](O)C(=O)[O-]")
    n=fresh(S,m)
    print(stereo(m)[0],stereo(n)[0],Chem.GetFormalCharge(n),n.GetAtomWithIdx(0).GetIsotope(),
          np.max(abs(m.GetConformer().GetPositions()-n.GetConformer().GetPositions())))
    assert stereo(m)==stereo(n) and Chem.GetFormalCharge(n)==-1
```

```text
::NEG-3
[13CH3][C@H](O)C(=O)[O-] [13CH3][C@H](O)C(=O)[O-] -1 13 0.0
[13CH3][C@@H](O)C(=O)[O-] [13CH3][C@@H](O)C(=O)[O-] -1 13 0.0
```

<a id="g-check"></a>

### G-check · Tautomers, permutations and mapping symmetry

The keto/enol pair and the enantiomer pair give distinct keys. Reversing atom order preserves canonical SMILES and changes key and equality. Each permuted record retains its own key through fresh JSON. The index-sensitive identity at `components/smallmoleculecomponent.py:261–292` matters for atom maps. It does not establish an error in chemical equivalence.

Two ways to match the acetate oxygens both invert exactly. `mapping/ligandatommapping.py:112–114,292–304` defines the reported change as $Q_A-Q_B$. Acetic acid to acetate gives +1 e and the reverse gives −1 e, independently of the oxygen permutation.

```python
# %% G-check
print("::G-check")
for sm,alt in [("CC(=O)C","C=C(O)C"),("C[C@H](O)F","C[C@@H](O)F")]:
    x=mol(sm)
    a,b=S.from_rdkit(x),S.from_rdkit(mol(alt))
    rev=Chem.RenumberAtoms(x,list(reversed(range(x.GetNumAtoms()))))
    restored=fresh(S,rev)
    c=S.from_rdkit(rev)
    print(sm,alt,"key,eq",a.key==b.key,a==b,"reorder",a.key==c.key,a==c,
          "same SMILES",stereo(x)==stereo(rev),"JSON key",S.from_rdkit(restored).key==c.key)
a,b=[S.from_rdkit(mol(s)) for s in ("CC(=O)O","CC(=O)[O-]")]
for o in [(2,3),(3,2)]:
    ab=LigandAtomMapping(a,b,{0:0,1:1,2:o[0],3:o[1]})
    ba=LigandAtomMapping(b,a,ab.componentB_to_componentA)
    print(o,ba.componentB_to_componentA==ab.componentA_to_componentB,
          ab.get_alchemical_charge_difference(),ba.get_alchemical_charge_difference(),
          a.total_charge-b.total_charge)
```

```text
::G-check
CC(=O)C C=C(O)C key,eq False False reorder False False same SMILES True JSON key True
C[C@H](O)F C[C@@H](O)F key,eq False False reorder False False same SMILES True JSON key True
(2, 3) True 1 -1 1
(3, 2) True 1 -1 1
```

<a id="g-pdb"></a>

### G-pdb · PDB and mmCIF coordinate round trips

Read the two supplied 181L forms, write each through `ProteinComponent` and read it again under a different name to avoid reusing the first instance. Compare Cartesian positions in Å against the original OpenMM readers. The fields are input shape, output count, maximum import and round-trip errors, then charges before and after. Both preserve 2,639 positions and the component charge of +7 e. This tests charge retention within each round trip. It does not independently certify the protonation assignment. See `components/proteincomponent.py:512–530,572–613`.

```python
# %% G-pdb
print("::G-pdb")
from openmm.app import PDBxFile
import openmm.unit as ou
for ext,reader,writer,ref in [("pdb",P.from_pdb_file,P.to_pdb_file,PDBFile),
                             ("cif",P.from_pdbx_file,P.to_pdbx_file,PDBxFile)]:
    path="gufe/src/gufe/tests/data/181l."+ext
    p=reader(path)
    buf=io.StringIO()
    writer(p,buf)
    coords=lambda a:a.to_openmm_positions().value_in_unit(ou.angstrom)
    q=reader(io.StringIO(buf.getvalue()),name="reloaded")
    x=np.array(ref(path).getPositions(asNumpy=True).value_in_unit(ou.angstrom))
    print(ext,x.shape,len(coords(q)),np.max(abs(x-coords(p))),np.max(abs(x-coords(q))),p.total_charge,q.total_charge)
```

```text
::G-pdb
pdb (2639, 3) 2639 0.0 0.0 7 7
cif (2639, 3) 2639 0.0 0.0 7 7
```

## deeptime

All transition matrices are row stochastic. Source and target are the singleton sets {0} and {2}. The independent first-passage calculation solves $(I-P_{CC})t=\mathbf 1$ with $C=\{0,1\}$, starting from state 0. Divergence is outgoing minus incoming flux at state 1. M12 and M13 use the same reversible transition matrix $A$ to test two different computations.

### Shared setup · `D.py`

```python
import numpy as np
from scipy.linalg import solve,eigvalsh,expm
from deeptime.markov import reactive_flux
from deeptime.markov.msm import MarkovStateModel
from deeptime.markov.tools import analysis as an
from deeptime.decomposition import TICA,VAMP
np.set_printoptions(precision=15)
def first(P): return solve(np.eye(2)-P[:2,:2],np.ones(2))[0]
def div(J): return (J.sum(axis=1)-J.sum(axis=0))[1]
A=np.array([[.05,.8,.15],[.8,.05,.15],[.15,.15,.7]])
```

<a id="m10"></a>

### M10 · A metastable state is treated as absorbing

The state with $P_{00}=0.999995$ has a positive escape probability. All three states communicate, so the eventual hit probability of state 2 equals 1 from every state. The direct SciPy solution of $(I-R_{CC})h_C=R_{C2}$ differs from one by about $10^{-11}$ owing to conditioning. The library instead returns $(0,0.5,1)$. The mean waiting time is long but finite.

**Cause and correction.** `markov/tools/analysis/dense/_hitting_probability.py:35–45` removes indices satisfying `np.isclose(diag(P),1)` with the default relative tolerance. Their boundary values are set to zero. Identify states that cannot reach the target via positive-probability edges, set those to zero and solve the remaining Dirichlet system. For this matrix an explicit nonzero exit check suffices.

```python
# %% M10
print("::M10")
R=np.array([[1-5e-6,5e-6,0],[.05,.9,.05],[0,.1,.9]])
h=an.hitting_probability(R,[2])
print("hit",h,"SciPy",solve(np.eye(2)-R[:2,:2],R[:2,2]),"MFPT",first(R))
print("max residual",max(abs((R@h-h)[:2])))
```

```text
::M10
hit [0.  0.5 1. ] SciPy [0.999999999986898 0.999999999993449] MFPT 400019.99999475887
max residual 2.5000000000000006e-06
```

<a id="m11"></a>

### M11 · A reversibility shortcut creates a sink in the reactive current

The driven ring has uniform stationary probability and a 3∶1 clockwise bias. The largest imbalance $|\pi_iP_{ij}-\pi_jP_{ji}|$ exceeds the requested $10^{-12}$ tolerance by nearly 5,000 times. The forward committor of state 1 is 0.75. Solving the backward problem with $`P^*_{ij}=\pi_jP_{ji}/\pi_i`$ gives 0.75 there as well. In the output, divergence means outgoing minus incoming current.

For $i\ne j$, $J_{ij}=\pi_iq_i^-P_{ij}q_j^+$ and $`J^\mathrm{net}_{ij}=\max(J_{ij}-J_{ji},0)`$. Both should balance at the intermediate node. The measured deficit is about 46% of source flux. The source flux itself agrees, but $k=J_{A\to}/\sum_i\pi_iq_i^-$ is 40% too large. Supplying the correct backward committor restores the independent MFPT.

**Cause and correction.** `markov/tools/analysis/_assessment.py:114–119` sets only `rtol=tol` in the dense comparison, leaving an absolute tolerance of $10^{-8}$. `markov/_reactive_flux.py:400–409` then sets $q^-=1-q^+$. Use an explicit absolute tolerance consistent with the requested accuracy and a relative check on the off-diagonal currents. For uncertain classification solve the reversed-chain problem and verify interior conservation.

```python
# %% M11
print("::M11")
q=2.**-27
P=np.array([[1-4*q,3*q,q],[q,1-4*q,3*q],[3*q,q,1-4*q]])
mu=np.ones(3)/3
r=reactive_flux(P,[0],[2],stationary_distribution=mu)
print("reversible",an.is_reversible(P,mu,tol=1e-12),"max DB error",np.max(abs(P-P.T))/3)
print("q+,q-",r.forward_committor,r.backward_committor)
print("gross,net divergence",div(r.gross_flux),div(r.net_flux))
print("flux,rate,MFPT",r.total_flux,r.rate,r.mfpt)
qm=np.array([1.,P[0,1]/(P[0,1]+P[2,1]),0.])
qp=np.array([0.,P[1,2]/(P[1,0]+P[1,2]),1.])
J=(mu*qm)[:,None]*P*qp
np.fill_diagonal(J,0)
print("ref",qp,qm,div(J),div(np.maximum(J-J.T,0)))
print("ref",J[0].sum(),1/first(P),first(P))
print("q- supplied",reactive_flux(P,[0],[2],stationary_distribution=mu,qminus=qm).mfpt)
```

```text
::M11
reversible True max DB error 4.967053731282552e-09
q+,q- [0.   0.75 1.  ] [1.   0.25 0.  ]
gross,net divergence -3.725290298461914e-09 -3.725290298461914e-09
flux,rate,MFPT 8.071462313334147e-09 1.9371509552001954e-08 51622203.07692307
ref [0.   0.75 1.  ] [1.   0.75 0.  ] 0.0 0.0
ref 8.071462313334147e-09 1.383679253714425e-08 72271084.30769232
q- supplied 72271084.3076923
```

<a id="m12"></a>

### M12 · The derivative follows a different relaxation mode

The stochastic symmetric matrix $A$ has eigenvalues $1,0.55,-0.75$. Its slowest finite timescale is $\tau=-1/\log|{-0.75}|$. A symmetric row-sum-preserving perturbation $A+hD$ shifts that eigenvalue by $2h$ while leaving 0.55 fixed. Therefore

$$
\frac{d\tau}{dh}=\frac{2}{-0.75\,\log^2(0.75)}=-32.2213056671 .
$$

Two central differences agree with this derivative. The returned sensitivity contracted with $D$ is effectively zero.

**Cause and correction.** `markov/tools/analysis/dense/_sensitivity.py:174–196` specifies descending timescales but sorts eigenvalues by signed value and uses $\log\lambda$. Order modes by the same $|\lambda|$ convention as the reported timescales. For a simple real mode use $d\tau=d\lambda/(\lambda\log^2|\lambda|)$ at unit lag, retaining the sign in the leading factor.

```python
# %% M12
print("::M12")
D=np.array([[1.,-1,0],[-1,1,0],[0,0,0]])
def slow(a): return -1/np.log(np.sort(abs(eigvalsh(a)))[-2])
print("times",an.timescales(A),"slope",np.sum(an.timescale_sensitivity(A,1)*D))
print("analytic",2/(-.75*np.log(.75)**2))
for h in [1e-5,1e-6]: print(h,(slow(A+h*D)-slow(A-h*D))/(2*h))
```

```text
::M12
times [              inf 3.476059496782214 1.672696736294469] slope (1.1102230246251565e-16+0j)
analytic -32.221305667119395
1e-05 -32.22130587197114
1e-06 -32.22130566982173
```

<a id="m13"></a>

### M13 · One-mode TICA scoring selects the smaller singular magnitude

The 600 one-hot transition pairs have count matrix $200A$. After centering, the two contrasts have eigenvalues −0.75 and 0.55. Both TICA and VAMP return a first coordinate with absolute correlation essentially 1 with the state 0 versus state 1 contrast. The VAMP-2 score for that coordinate is $1+0.75^2=1.5625$ including the constant. TICA reports $1+0.55^2$. Both methods recover $1+0.75^2+0.55^2=1.865$ when retaining both modes.

**Cause and correction.** `decomposition/_tica.py:163–164` exposes signed eigenvalues as singular values. `decomposition/_score.py:95–101` resorts by signed value before truncation. Lines 114–120 score the resulting subspace and restore the constant. Select by descending singular magnitude for truncation and use the same permutation for both vector sets, preserving the signed eigenvalues for calculations that require them.

```python
# %% M13
print("::M13")
i,j=np.indices(A.shape)
counts=np.rint(200*A).astype(int).ravel()
x,y=[np.eye(3)[np.repeat(z.ravel(),counts)] for z in (i,j)]
for est in (TICA,VAMP):
    m=est(lagtime=1,scaling=None).fit((x,y)).fetch_model()
    z=m.transform(x)[:,0]
    print(est.__name__,m.singular_values,m.score(r=2,dim=1),m.score(r=2,dim=2))
    print("abs corr with contrast",abs(np.corrcoef(z,x[:,0]-x[:,1])[0,1]))
print("ref",1+max(abs(eigvalsh(A)[:-1]))**2,1+sum(eigvalsh(A)[:-1]**2))
```

```text
::M13
TICA [-0.75               0.550000000000001] 1.3025000000000007 1.865000000000001
abs corr with contrast 0.9999999999999971
VAMP [0.75              0.550000000000001] 1.5625000000000004 1.8650000000000015
abs corr with contrast 0.999999999999997
ref 1.5625 1.8649999999999998
```

<a id="neg-4"></a>

### NEG-4 · Stationarity, reversible flux and generator reconstruction agree

For the reversible chain, solving $\pi T=\pi$ gives $(0.4,0.2,0.4)$. The interior committor is $0.3/(0.2+0.3)=0.6$. Source flux is $0.4(0.1)(0.6)=0.024$ and MFPT is 20 lag steps, or 100 frames. Gross and net divergence are below $6\times10^{-17}$. The factor of five is explicitly required by `markov/msm/_markov_state_model.py:632,1009` and `markov/_reactive_flux.py:139–145`.

A separate symmetric two-state chain has nontrivial eigenvalue 0.6 over two time units. For the generator with off-diagonal rate $k$, $e^{-4k}=0.6$. The estimated generator has zero row sums and its SciPy exponential reconstructs the input transition probabilities. See `markov/tools/estimation/dense/ratematrix.py:225–236`.

```python
# %% NEG-4
print("::NEG-4")
T=np.array([[.9,.1,0],[.2,.5,.3],[0,.15,.85]])
msm=MarkovStateModel(T,lagtime=5)
pi=msm.stationary_distribution
r=msm.reactive_flux([0],[2])
print("pi, DB",pi,np.max(abs(pi[:,None]*T-(pi[:,None]*T).T)))
print("q+,q-",r.forward_committor,r.backward_committor)
print("flux,div",r.total_flux,div(r.gross_flux),div(r.net_flux))
print("MFPT frames,lags,ref frames",msm.mfpt([0],[2]),r.mfpt,first(T)*5)
assert abs(r.mfpt*5-first(T)*5)<1e-12
from deeptime.markov.tools.estimation import rate_matrix
K=rate_matrix(np.array([[80,20],[20,80]]),dt=2.,method="truncated_log")
print("K01,ref,max rowsum,reconstruction",K[0,1],-np.log(.6)/4,
      max(abs(K.sum(1))),np.max(abs(expm(2*K)-[[.8,.2],[.2,.8]])))
```

```text
::NEG-4
pi, DB [0.4 0.2 0.4] 9.020562075079397e-17
q+,q- [0.  0.6 1. ] [1.  0.4 0. ]
flux,div 0.024000000000000025 -5.551115123125783e-17 -5.551115123125783e-17
MFPT frames,lags,ref frames 100.00000000000003 19.999999999999993 100.00000000000003
K01,ref,max rowsum,reconstruction 0.12770640594149765 0.12770640594149768 0.0 2.7755575615628914e-17
```

<a id="d-check"></a>

### D-check · WHAM reference, MBAR initialization and TRAM sample weights

The two biased windows interchange the 2∶1 state populations. The second window adds 1.25 in reduced energy units. Symmetry fixes $f_1-f_0=1.25$ and unbiased state-0 mass at 1/2. Adding a global offset of 4 should leave these quantities unchanged. In this revision the MBAR calculation is the TRAM initializer (`markov/msm/tram/_tram.py:237–247`). WHAM is implemented here as the independent binned SciPy reference. It is not a separate deeptime estimator in this test.

With histograms $H_{ki}$, totals $N_k$ and bias $b_{ik}$, iterate the identity $p_i\propto\sum_k H_{ki}/[\sum_k N_k\exp(f_k-b_{ik})]$ by solving the scalar equation for the difference of $f_k=-\log\sum_i p_i\exp(-b_{ik})$. MBAR column sums use weights reconstructed from its fitted offsets. TRAM rows give the target index (−1 for unbiased), total returned weight and mass of state 0. The target masses are 1/2, 2/3 and 1/3. The log-weight normalization is at `markov/msm/tram/_tram_model.py:314–318`.

```python
# %% D-check
print("::D-check")
from deeptime.markov.msm.tram import TRAM
from deeptime.markov.msm.tram._tram_bindings import tram
from scipy.optimize import brentq
from scipy.special import logsumexp
d=[np.tile(a,60).astype(np.int32) for a in ([0,0,1],[1,1,0])]
tt=[np.full_like(t,i) for i,t in enumerate(d)]
H=np.array([np.bincount(t) for t in d])
N=H.sum(1).astype(np.int32)
for c in (0.,4.):
    bias=np.array([[0.,np.log(2)],[np.log(2),0.]])+[c,c+1.25]
    b=[bias[t] for t in d]
    def wham(delta):
        den=np.exp([0,delta]-bias)@N
        prob=H.sum(0)/den
        f=-np.log(prob@np.exp(-bias))
        return f[1]-f[0]-delta
    f=tram.initialize_free_energies_mbar(np.concatenate(b),N,1000,1e-12,1,lambda **kw: None)
    logw=f-np.concatenate(b)
    mw=np.exp(logw-logsumexp(logw+np.log(N),axis=1)[:,None])
    m=TRAM(maxerr=1e-12,init_maxerr=1e-12).fit((d,b,tt)).fetch_model()
    print("shift,WHAM,MBAR,TRAM",c,brentq(wham,-5,5),f[1]-f[0],np.diff(m.therm_state_energies)[0])
    print("MBAR sums",mw.sum(0))
    for k in [-1,0,1]:
        w=np.exp(np.concatenate(m.compute_sample_weights_log(d,b,k)))
        print("TRAM",k,w.sum(),w[np.concatenate(d)==0].sum())
```

```text
::D-check
shift,WHAM,MBAR,TRAM 0.0 1.25 1.2499999999999512 1.2500000000000013
MBAR sums [1.000000000000019 0.999999999999978]
TRAM -1 1.0000000000000002 0.5000000000000026
TRAM 0 1.0 0.6666666666666689
TRAM 1 0.9999999999999997 0.3333333333333356
shift,WHAM,MBAR,TRAM 4.0 1.2499999999999998 1.2499999999999512 1.2500000000000018
MBAR sums [1.000000000000019 0.999999999999978]
TRAM -1 1.0000000000000002 0.5000000000000026
TRAM 0 1.0 0.6666666666666689
TRAM 1 0.9999999999999997 0.3333333333333356
```

## openmm-ml

An analytic potential registered through the public factory adds $U_\mathrm{probe}=50(r-0.30)^2$ between the first and last ML indices, including a generated cap when present. It uses the periodic minimum image. This isolates the mechanical embedding in `MLPotential.createMixedSystem` from any particular learned model or checkpoint. The MM references use the unmodified OpenMM systems. `ef` reports energy, the x force on atom 0 and the last particle's x coordinate, or the full energy and force array on request.

The interpolation contract in `mlpotential.py:341–353` requires $U_\lambda=(1-\lambda)U_\mathrm{MM}+\lambda U_\mathrm{mixed}$ and the same linear combination for forces at fixed positions. The parameter `eta` independently controls MM alchemy. Coordinates are in nm. The probe stiffness is 100 kJ mol⁻¹ nm⁻². The box vectors are rows.

### Shared setup · `O.py`

```python
import openmm as mm, openmm.app as app, openmm.unit as u
import numpy as np
from openmmml.mlpotential import MLPotential, MLPotentialImpl, MLPotentialImplFactory
class Probe(MLPotentialImpl):
    def getMLLongRange(self): return False
    def addForces(self,topology,system,atoms,forceGroup,**kw):
        f=mm.CustomBondForce('50*(r-0.3)^2')
        f.setUsesPeriodicBoundaryConditions(True)
        f.addBond(atoms[0],atoms[-1],[])
        f.setForceGroup(forceGroup)
        system.addForce(f)
class Factory(MLPotentialImplFactory):
    def createImpl(self,name,**kw): return Probe()
MLPotential.registerImplFactory('probe',Factory())
pot=MLPotential('probe')
def ef(sys,x,lam=None,eta=None,full=False):
    it=mm.VerletIntegrator(.001)
    ctx=mm.Context(sys,it,mm.Platform.getPlatformByName('Reference'))
    if lam is not None: ctx.setParameter('lambda_interpolate',lam)
    if eta is not None: ctx.setParameter('eta',eta)
    ctx.setPositions(x)
    ctx.computeVirtualSites()
    st=ctx.getState(getEnergy=True,getForces=True,getPositions=True)
    if full: return st.getPotentialEnergy()._value,st.getForces(asNumpy=True)._value
    return np.array([st.getPotentialEnergy()._value,st.getForces(asNumpy=True)._value[0,0],
                     st.getPositions(asNumpy=True)._value[-1,0]])
def make(els):
    t=app.Topology()
    c=t.addChain()
    s=mm.System()
    s.setDefaultPeriodicBoxVectors(*[mm.Vec3(*v) for v in 3*np.eye(3)])
    t.setPeriodicBoxVectors(s.getDefaultPeriodicBoxVectors())
    for el in els:
        e=app.Element.getBySymbol(el)
        t.addAtom(el,e,t.addResidue('LIG',c))
        s.addParticle(e.mass)
    return t,s
np.set_printoptions(precision=14)
K=138.93545764438198
box=np.array([[3.,0,0],[.6,2.8,0],[.2,.1,3.]])
def triclinic(t,s):
    s.setDefaultPeriodicBoxVectors(*[mm.Vec3(*v) for v in box])
    t.setPeriodicBoxVectors(s.getDefaultPeriodicBoxVectors())
```

<a id="m14"></a>

### M14 · Nonbonded parameter offsets violate the endpoint identities

Two complementary alchemical checks use the same physical requirement. At the MM endpoint the model must retain every MM parameter dependence. A purely internal MM term replaced by the ML potential must cease to contribute at the mixed endpoint.

**Particle offsets.** The Na/Cl pair has $q_0=1-\eta$ and $q_1=-1+\eta$. At $\eta=0.5$ the internal Coulomb energy should be one quarter of the initial value. The neutral third site leaves its LJ terms unchanged. At $\lambda=0$ the hybrid retains the original charge product. The small discrepancy at $\eta=0$ follows from the rounded Coulomb constant in the reconstruction. `embeddings/utilities.py:450–473,492–504,521–535` reads base values and builds fixed pair coefficients. Replace these coefficients with the actual $q_i(\eta)q_j(\eta)$ and corresponding offset-dependent LJ mixing, or evaluate the full parameterized MM difference.

The charge change alone predicts $(\Delta U,\Delta F_{0x})=0.75K(1/r,-1/r^2)$ at $r=0.4$ nm. The independent MM system gives $(260.50398308321627,-651.2599577080407)$ as $\eta$ changes from 0 to 0.5. The interpolated system at $\lambda=0$ changes by $(0,0)$. At $\lambda=1$ the same zero response is correct because the internal MM pair has been replaced.

**Exception offsets.** The four-carbon test changes only an internal 1–4 exception. Its mixed energy and force should be invariant. The residual is exactly the offset contribution $-0.02K/r$ with $F_{0x}=0.02K(0.39)/r^3$. `embeddings/mechanicalembedding.py:132–154` replaces the base exception but leaves the indexed parameter offset active. Zero or remap the offset on excluded internal pairs when building the mixed system. Preserve offsets on MM and cross-boundary interactions.

```python
# %% M14
print("::M14")
def ions():
    t,s=make(['Na','Cl','O'])
    f=mm.NonbondedForce()
    for q,sig,ep in [(1,.25,.1),(-1,.44,.4),(0,.315,.63)]:
        f.addParticle(q,sig,ep)
    f.addGlobalParameter('eta',0)
    f.addParticleParameterOffset('eta',0,-1,0,0)
    f.addParticleParameterOffset('eta',1,1,0,0)
    s.addForce(f)
    x=[[0,0,0],[.4,0,0],[0,.5,0]]
    h=pot.createMixedSystem(t,s,[0,1],interpolate=True)
    for eta in (0,.5):
        print('ions eta',eta,'MM',ef(s,x,None,eta)[:2],'lambda0',ef(h,x,0,eta)[:2])
ions()
def chain():
    t,s=make(['C']*4+['O'])
    a=list(t.atoms())
    for i in range(3): t.addBond(a[i],a[i+1])
    f=mm.NonbondedForce()
    for q in [.2,-.2,-.2,.2,0]: f.addParticle(q,.34,.25)
    f.createExceptionsFromBonds([(0,1),(1,2),(2,3)],.833333,.5)
    j=next(k for k in range(f.getNumExceptions()) if set(f.getExceptionParameters(k)[:2])=={0,3})
    f.addGlobalParameter('eta',0)
    f.addExceptionParameterOffset('eta',j,-.02,0,0)
    s.addForce(f)
    x=[[0,0,0],[.13,.08,0],[.26,0,0],[.39,.08,0],[0,.5,0]]
    h=pot.createMixedSystem(t,s,[0,1,2,3])
    print('exception delta', (ef(h,x,eta=1)-ef(h,x,eta=0))[:2],'ref',0,0)
    r=np.hypot(.39,.08)
    print("offset contribution",-K*.02/r,K*.02*.39/r**3)
chain()
```

```text
::M14
ions eta 0 MM [-347.644776601434   869.2192779985955] lambda0 [-347.64477249047894  869.2192677212078 ]
ions eta 0.5 MM [-87.14079351821773 217.9593202905549 ] lambda0 [-347.64477249047894  869.2192677212078 ]
exception delta [-6.97956664222041 17.17369710073161] ref 0 0
offset contribution -6.979566642220407 17.1736971007316
```

<a id="m15"></a>

### M15 · A periodic link atom points in the wrong direction after wrapping

The three-carbon system has periodic harmonic bonds, each at its 0.154 nm equilibrium length. The last carbon at 3.104 nm and its image at 0.104 nm describe the same bond. OpenMM gives identical MM energy and force. The ML cap should lie at $2.95+0.107=3.057$ nm in either representation. The printed mixed vector is $(U,F_{0x},x_\mathrm{cap})$. The observed 0.214 nm displacement changes the energy by 3.1244 kJ mol⁻¹.

**Cause and correction.** `embeddings/utilities.py:147–155` sets the local x axis using raw parent weights $(-1,+1)$. The raw displacement changes sign at the boundary. With $\mathbf d=\mathrm{minimumImage}(\mathbf r_\mathrm{MM}-\mathbf r_\mathrm{ML})$, place the cap at $\mathbf r_\mathrm{ML}+0.107\,\mathbf d/\|\mathbf d\|$ and propagate its force through the same geometry. Keeping linked parents in the same molecular image is also a practical input workaround. This test explicitly enables periodic bonded interactions.

```python
# %% M15
print("::M15")
def cap():
    t,s=make(['C']*3)
    triclinic(t,s)
    a=list(t.atoms())
    for i in range(2): t.addBond(a[i],a[i+1])
    f=mm.HarmonicBondForce()
    f.setUsesPeriodicBoundaryConditions(True)
    for i in range(2): f.addBond(i,i+1,.154,100000)
    s.addForce(f)
    h=pot.createMixedSystem(t,s,[0,1])
    for b in (3.104,.104):
        x=[[2.796,0,0],[2.95,0,0],[b,0,0]]
        print('cap',b,'MM',ef(s,x)[:2],'mixed',ef(h,x+[[0,0,0]]))
cap()
print("ref",50*(.154+.107-.3)**2,100*(.154+.107-.3),2.95+.107)
```

```text
::M15
cap 3.104 MM [6.85631060201856e-27 3.60822483003176e-11] mixed [ 0.07605          -3.89999999999994  3.057           ]
cap 0.104 MM [6.85631060201856e-27 3.60822483003176e-11] mixed [  3.20045          -25.29999999999998   2.843           ]
ref 0.07604999999999991 -3.8999999999999977 3.0570000000000004
```

<a id="m16"></a>

### M16 · Reaction-field electrostatics are missing at the MM endpoint

Three rigid TIP3P waters occupy a triclinic cell. The first two waters form the ML selection. For each method the rows show $\lambda$, measured $(U,F_{0x})$ and the linear combination of a pure-MM system and a separately constructed mixed system. At λ = 1 the endpoint agrees. With `CutoffPeriodic`, the λ = 0 residual is $(0.32540137247338,5.554040442912)$ and halves at λ = 0.5. The constraint counts are 9 initially, 3 after removing internal ML constraints and 9 with `removeConstraints=False`, consistent with `mlpotential.py:418–427`.

**Cause and correction.** `embeddings/utilities.py:499–505,510–537` rebuilds the removed nonbonded pairs as bare Coulomb plus LJ bonds. `CutoffPeriodic` instead uses $Kq_iq_j(1/r+k_\mathrm{rf}r^2-c_\mathrm{rf})$ inside $r_c$. Here $r_c=1$ nm, $k_\mathrm{rf}=(\epsilon_r-1)/[(2\epsilon_r+1)r_c^3]$ and $c_\mathrm{rf}=3\epsilon_r/[(2\epsilon_r+1)r_c]$. Every inter-water pair between the first two waters lies within the cutoff. Their summed energy error is

$$
\sum_{i\in W_1,j\in W_2} q_i q_j
\left[(K_b-K)/r_{ij}-K(k_\mathrm{rf}r_{ij}^2-c_\mathrm{rf})\right].
$$

The direct sum and its negative gradient reproduce both residuals. $K_b=138.935456$ is the hard-coded coefficient and $K$ the OpenMM reference coefficient. The `NoCutoff` comparison isolates their much smaller difference. Reconstruct the original nonbonded kernel with its cutoff, dielectric, switching and periodicity, or evaluate the original and modified forces with their native settings. Retain the separate semantics of explicit exceptions.

```python
# %% M16
print("::M16")
t=app.Topology()
c=t.addChain()
x=[]
angle=np.deg2rad(104.52/2)
dx,dy=.09572*np.array([np.cos(angle),np.sin(angle)])
for z in [0,.36,.85]:
    r=t.addResidue("HOH",c)
    o=t.addAtom("O",app.element.oxygen,r)
    for n in ["H1","H2"]: t.addBond(o,t.addAtom(n,app.element.hydrogen,r))
    x.extend([[z,0,0],[z+dx,dy,0],[z+dx,-dy,0]])
x=np.array(x)
t.setPeriodicBoxVectors(tuple(mm.Vec3(*v) for v in box)*u.nanometer)
for method in [app.NoCutoff,app.CutoffPeriodic]:
    s=app.ForceField("tip3p.xml").createSystem(t,nonbondedMethod=method,
        nonbondedCutoff=1*u.nanometer,rigidWater=True,removeCMMotion=False)
    f=next(f for f in s.getForces() if isinstance(f,mm.NonbondedForce))
    f.setUseDispersionCorrection(False)
    h=pot.createMixedSystem(t,s,range(6),interpolate=True)
    m=pot.createMixedSystem(t,s,range(6))
    keep=pot.createMixedSystem(t,s,range(6),removeConstraints=False)
    v0,v1=ef(s,x)[:2],ef(m,x)[:2]
    print(method,"constraints original/default/keep",s.getNumConstraints(),
          h.getNumConstraints(),keep.getNumConstraints())
    for l in [0,.5,1]:
        print(l,ef(h,x,l)[:2],"ref",(1-l)*v0+l*v1)
    if method==app.CutoffPeriodic:
        e=f.getReactionFieldDielectric()
        kr,cr=(e-1)/(2*e+1),3*e/(2*e+1)
        q=[f.getParticleParameters(i)[0]._value for i in range(6)]
        delta=np.zeros(2)
        for i in range(3):
            for j in range(3,6):
                d=x[i]-x[j]
                r=np.linalg.norm(d)
                dk=138.935456-K
                delta+=q[i]*q[j]*np.array([dk/r-K*(kr*r*r-cr),
                                (dk/r**3+2*K*kr)*d[0] if i==0 else 0])
        print("observed",ef(h,x,0)[:2]-v0,"predicted",delta)
```

```text
::M16
NoCutoff constraints original/default/keep 9 3 9
0 [ -18.69936186976928 -236.04311390546965] ref [ -18.69936200896348 -236.0431165106542 ]
0.5 [ -12.11131790489351 -120.78044390791784] ref [ -12.11131797449061 -120.78044521051012]
1 [-5.52327394001774 -5.51777391036605] ref [-5.52327394001774 -5.51777391036605]
CutoffPeriodic constraints original/default/keep 9 3 9
0 [ -19.3501643363277 -241.597151743197 ] ref [ -19.67556570880108 -247.151192186109  ]
0.5 [ -12.76212037145193 -126.33448174564519] ref [ -12.92482105768862 -129.1115019671012 ]
1 [ -6.17407640657616 -11.0718117480934 ] ref [ -6.17407640657616 -11.0718117480934 ]
observed [0.32540137247338 5.554040442912  ] predicted [0.32540137247332 5.55404044291203]
```

<a id="neg-5"></a>

### NEG-5 · An independent triclinic force sum closes at both endpoints and the midpoint

Two carbon sites form the ML region and two oxygen sites remain MM. The ML pair crosses the tilted second box vector. A scaled cross-boundary exception on (0,2) and a complete exclusion on (1,3) test preservation of mixed contacts. The analytic reference enumerates 27 images, uses $z=(\sigma/r)^6$, $U_\mathrm{LJ}=4\epsilon(z^2-z)$ and $\mathbf F_i=24\epsilon(2z^2-z)(\mathbf r_i-\mathbf r_j)/r^2$. Only pair (0,1) interpolates to the analytic probe. All ordinary pairs in the sum lie inside the cutoff. Dispersion corrections are disabled.

The first two rows of results (each followed by a force line) test pure MM and direct mixed construction. The next three test interpolation. Across all five evaluations, the largest component error is $8.89\times10^{-16}$ or less and the net-force norm is below $4.47\times10^{-16}$. A $10^{-6}$ nm central difference independently verifies $F_{0y}$. See `embeddings/mechanicalembedding.py:132–157,183–200` and `embeddings/utilities.py:571–584`.

**Length units and image choice.** A supplementary evaluation used two bonded dimers, each with $U_b=100(r-0.28)^2$ in native units. The first bond was interpolated to the same probe. The box rows in nm were $(3,0,0),(0.6,3,0),(0.2,0.4,3)$. Coordinates in nm were $(0.1,0.2,0.1),(0.45,0.2,0.1),(0.18,0.62,0.1),(0.48,0.62,0.1)$. With zero charges, $\sigma=0.32$ nm and a 1.1 nm cutoff, the only LJ pairs were (0,2), (0,3) and (1,2) with $\epsilon=0.125,0.25,0.25$ kJ mol⁻¹. Translating the second dimer by box vector 2 and supplying `10*y*u.angstrom` for the translated coordinates $y$ gave the same energy and $F_{0x}$ as the original nm coordinates within $1.78\times10^{-15}$ in their respective units. For $\lambda=0,0.5,1$, measured $F_{0x}$ values were 14.36576554294684, 9.865765542946844 and 5.365765542946849. Independent analytic values were 14.365765542946841, 9.865765542946846 and 5.365765542946851.

```python
# %% NEG-5
print("::NEG-5")
from itertools import product
t,s=make(["C","C","O","O"])
triclinic(t,s)
f=mm.NonbondedForce()
f.setNonbondedMethod(f.CutoffPeriodic)
f.setCutoffDistance(1.)
f.setUseDispersionCorrection(False)
f.setExceptionsUsePeriodicBoundaryConditions(True)
for i in range(4): f.addParticle(0,.32,.4)
f.addException(0,2,0,.30,.10)
f.addException(1,3,0,1.,0)
s.addForce(f)
x=np.array([[1.4,2.65,1],[.8,.25,1],[1.9,2.65,1],[1.9,2.15,1]])
m=pot.createMixedSystem(t,s,[0,1])
h=pot.createMixedSystem(t,s,[0,1],interpolate=True)
def analytical(l):
    E=0.
    F=np.zeros_like(x)
    for i in range(4):
        for j in range(i+1,4):
            d=min((x[i]-x[j]+np.array(k)@box for k in product([-1,0,1],repeat=3)),key=np.linalg.norm)
            r=np.linalg.norm(d)
            sig,eps={(0,2):(.3,.1),(1,3):(1.,0.)}.get((i,j),(.32,.4))
            z=(sig/r)**6
            w=l if (i,j)==(0,1) else 0.
            E+=(1-w)*4*eps*(z*z-z)+w*50*(r-.3)**2
            v=((1-w)*24*eps*(2*z*z-z)/r**2-w*100*(r-.3)/r)*d
            F[i]+=v
            F[j]-=v
    return E,F
for sys,l in [(s,0),(m,1),(h,0),(h,.5),(h,1)]:
    lam=l if sys is h else None
    E,F=ef(sys,x,lam,full=True)
    a,b=analytical(l)
    delta=np.zeros_like(x)
    delta[0,1]=1e-6
    fd=(ef(sys,x-delta,lam)[0]-ef(sys,x+delta,lam)[0])/2e-6
    print(l,"E,ref",E,a,"max dF",np.max(abs(F-b)),"sumF",np.linalg.norm(F.sum(0)))
    print("Fy0,ref,FD",F[0,1],b[0,1],fd)
    assert abs(E-a)<1e-12 and np.max(abs(F-b))<1e-12 and abs(F[0,1]-fd)<1e-7
```

```text
::NEG-5
0 E,ref -0.4678306935248723 -0.4678306935248723 max dF 8.881784197001252e-16 sumF 1.3877787807814457e-17
Fy0,ref,FD 2.9118744545336614 2.9118744545336623 2.9118744546696718
1 E,ref 0.3416485436975272 0.34164854369752723 max dF 4.440892098500626e-16 sumF 4.443059973708341e-16
Fy0,ref,FD 9.918953337861653 9.918953337861653 9.918953339238534
0 E,ref -0.4678306935248723 -0.4678306935248723 max dF 8.881784197001252e-16 sumF 1.3877787807814457e-17
Fy0,ref,FD 2.9118744545336614 2.9118744545336623 2.911874454641916
0.5 E,ref -0.06309107491367255 -0.06309107491367257 max dF 4.440892098500626e-16 sumF 4.460365043975677e-16
Fy0,ref,FD 6.4154138961976575 6.4154138961976575 6.415413896940225
1 E,ref 0.3416485436975272 0.34164854369752723 max dF 4.440892098500626e-16 sumF 4.443059973708341e-16
Fy0,ref,FD 9.918953337861653 9.918953337861653 9.918953339238534
```

## Verification record

The five Python programs reconstructed from the Markdown code blocks were run in the matching CPU environments. All five returned 0 and their standard output matched the recorded output byte for byte, including each of the 16 discrepancy markers, five NEG markers and six supplementary checks. Each of the 27 cards was also executed in a fresh process with just its own shared setup. All 27 returned 0 and reproduced their individual transcripts exactly. The examples isolate observable effects at the reported revisions. No package implementation was changed and the proposed corrections have not been applied or tested as patches.

## Cleanup verification

The remote work tree was already absent when the final cleanup step checked it. A fresh SSH connection with connection sharing disabled ran the following test and returned exit code 0. This confirms that the requested path contained neither a directory nor a symbolic link. No remote environment or intermediate result is required to read the scripts and transcripts in this report.

```sh
test ! -e $WORKDIR && test ! -L $WORKDIR
```
