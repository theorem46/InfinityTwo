# The Boundary Replaces Infinity II — Validation Archive

### Computational validation for *The Withdrawal Principle for the Advection, Wave, Laplace, Poisson, Heat and Viscous Burgers Equations*

**Author:** Dr. David Swanagon
**Affiliation:** ORCID: 0009-0005-9506-4609, Dallas, Texas, United States

---

## 📄 Read the paper

The manuscript is **not** hosted in this repository. It is published open access:

| | |
| --- | --- |
| **Zenodo** | Swanagon, D. (2026). The Boundary Replaces Infinity II: The Withdrawal Principle for the Advection, Wave, Laplace, Poisson, Heat and Viscous Burgers Equations (Version 1). Zenodo. https://doi.org/10.5281/zenodo.25438011 |
| **ResearchGate** | https://www.researchgate.net/publication/419610454_The_Boundary_Replaces_Infinity_II_The_Withdrawal_Principle_for_the_Advection_Wave_Laplace_Poisson_Heat_and_Viscous_Burgers_Equations |

This repository contains only the experiments behind the paper's appendices and their recorded output, so that any claim in the paper can be re-run and checked independently.

---

## 1. What the paper claims

That **the boundary replaces infinity**, and that the boundary can be constructed.

The first paper of this series showed that a boundary assertion and the relational structure it forces resolve the inviscid Burgers equation exactly, with no continuum. This paper shows how such a boundary is constructed, and that the construction holds across the classical types of partial differential equation: linear advection and the wave equation (hyperbolic), Laplace's and Poisson's equations with held ends (elliptic), the heat equation (parabolic), and viscous Burgers.

**The withdrawal principle.** Take the classical resolution of the equation as posed and withdraw each object of the continuum in turn: the derivative, the limit, rendered real magnitudes, the completed collection of points, and with them the integral and the transcendental functions. Each withdrawal either names a finite item of the problem, which enters the boundary as contents and counts, or names nothing, and nothing enters. What stands when everything is withdrawn is the boundary assertion. It is the only decision; everything after it is forced.

**The calculation is forced, not modelled.** Relational Lysis is primitive. The assertion forces the operator of its contents, unique and uniform at radius one, and each reading is that operator's law:

| Equation | Boundary items | The reading |
| --- | --- | --- |
| Linear advection | *M*, *P*, *V*, *Q*, *C*, *k* | content *i* stands at *P*ᵢ + *k* *C* / *Q* and carries *V*ᵢ |
| Wave | *M*, *P*, *V*, *V*¹, *Q*, *k* | *R*ᵢ₋ₖ + *L*ᵢ₊ₖ + *m*(*k*) + (−1)ⁱ *c*(*k*) |
| Laplace | *N*, *P*, *A*, *B*, *Q* | (*A*(*N* + 1 − *i*) + *B* *i*) / (*N* + 1) |
| Poisson | *N*, *P*, *A*, *B*, *G*, *Q* | one pass: first step (*B* − *A* + *T*) / (*N* + 1), each further step less the source count |
| Heat | *M*, *P*, *V*, *Q*, *k* | 2⁻ᵏ Σ *c*ₖ(*d*) *V*ᵢ₊d, with *c*ₖ(*d*) the count of paths of *k* transfers |
| Viscous Burgers | *M*, *P*, *φ*, *k* | the ratio *φ*ᵢ₊₁(*k*) : *φ*ᵢ₋₁(*k*) |

Integers are added, subtracted, multiplied and divided; nothing else is done. No stage is formed on the way to another: the answer at stage *k* is read from the boundary directly.

Four consequences are measured here rather than asserted:

**Every classical resolution needs the continuum, and no reading uses it.** Each of the six classical resolutions fails at the first continuum object withdrawn. Each reading completes under every withdrawal with the identical exact answer, and each boundary is sufficient and minimal: the reading consumes exactly the items the withdrawal leaves, and cannot complete with any one removed.

**Tricks do not protect the continuum.** A classical method that looks finite and keeps the continuum inside meets one of three outcomes once the continuum is withdrawn: it fails, it depends on a parameter the problem does not fix (a Courant number, a step ratio, a sweep count, a relaxation factor, a series order), or it becomes the reading. Of 23 moves examined, 5 fail, 11 depend on such a parameter, and 7 become the reading. There is no fourth outcome.

**The continuum's share grows as the equation hardens; the boundary's does not.** The classical resolutions reach four continuum objects for advection, add the integral for the wave and Poisson's equations, and add the transcendental functions for the heat equation and viscous Burgers. The boundary holds counts, positions and the stage at every rung.

**Exact, bounded and easier to compute.** Every reading is exact in counts and ratios and stays within a capacity bound fixed at genesis by the asserted counts. It costs less than every classical method at every tabled row: 365 to 109,579 times fewer operations for advection, 35 to 40,671 for the wave equation, 2.0 to 14,978 for Poisson's equation, 1.3 to 284 for the heat equation and 9.2 to 109 for viscous Burgers. Advection is read at *t* = 300 in the 514 operations it takes at *t* = 3; the upwind scheme takes 18,774,528 and stands 1.24 from the answer.

## 2. Foundational papers

This work rests on the Relational Lysis framework:

* Swanagon, D. (2026). *Relational Lysis: The Primitive Architecture of Structure, Constants, and Physical Law.* Zenodo. https://doi.org/10.5281/zenodo.21496929 — cited as **P1**
* Swanagon, D. (2026). *Relational Lysis and the Necessity of Geometric Solved States: A Structural Resolution of the Yang–Mills Mass Gap.* Zenodo. https://doi.org/10.5281/zenodo.19116249 — cited as **P2**
* Swanagon, D. (2026). *Relational Lysis and the Three-Body Problem: A Deterministic Derivation of Newtonian Gravity and General Relativity from Solved-State Geometry.* Zenodo. https://doi.org/10.5281/zenodo.19144445 — cited as **P3**
* Swanagon, D. (2026). *Relational Lysis and Computational Efficiency: An Introductory Examination of the P vs NP Problem Using Relational Structure.* Zenodo. https://doi.org/10.5281/zenodo.23305964 — cited as **P4**
* Swanagon, D. (2026). *Relational Lysis and Computational Efficiency II: The Resolution of 3-SAT by Boundary Assertion.* Zenodo. https://doi.org/10.5281/zenodo.23401824 — cited as **P5**
* Swanagon, D. (2026). *The Boundary Replaces Infinity: Relational Lysis and Burgers' Equation without the Continuum.* Zenodo. https://doi.org/10.5281/zenodo.25306674 — cited as **P6**

## 3. Contents

```
Scripts/            the nine experiment programs, one per appendix, plus the
                    four modules they share
Experiment Logs/    recorded output of each program, as published
LICENSE
```

The four shared modules are not experiments. `Scripts/wave_core.py` is the reading for linear advection and for the wave equation; `Scripts/elliptic_core.py` is the reading for Laplace's and Poisson's equations with held ends; `Scripts/exchange_core.py` is the reading for the heat equation and for viscous Burgers. All three are in counts and ratios only, which Appendix A certifies on their syntax trees. `Scripts/classical.py` implements the classical solutions and the classical grid schemes and solvers, and imports no Relational Lysis module, which Appendices C to F check. All four must stay beside the programs.

## 4. Running the experiments

Python 3.8 or later. No third-party dependencies.

```bash
python3 -I Scripts/A_withdrawal.py
python3 -I Scripts/B_advection.py
python3 -I Scripts/C_wave.py
python3 -I Scripts/D_elliptic.py
python3 -I Scripts/E_heat.py
python3 -I Scripts/F_viscous.py
python3 -I Scripts/G_challenge.py
python3 -I Scripts/J_worked_examples.py
python3 -I Scripts/H_mutation_audit.py
```

Each program is self-contained, resolves its own paths, uses fixed seeds, prints its structural output followed by its verdicts, and exits non-zero if any check fails. They may be run from any working directory. Output should match `Experiment Logs/` exactly. H is run last and takes the longest, since it runs the protocols once per injected fault.

## 5. What each experiment establishes

| Program | Appendix | Establishes |
| --- | --- | --- |
| `A_withdrawal.py` | A | **The withdrawal principle.** For each of the six problems the continuum's objects are withdrawn singly and cumulatively. The classical resolution fails at the first withdrawal in every row; the reading completes in every row with the identical answer. The boundary the withdrawal leaves is shown sufficient and minimal, and the three reading modules are certified to use exact ratios only. |
| `B_advection.py` | B | **Linear advection.** The one-pass reading against an independent stage-by-stage route; no two contents meet; the upwind scheme at Courant number one, stepped in exact arithmetic, returns the reading; the continuum, upwind and Lax–Wendroff measured against the finite answer; cost 2*M* + 2 at every stage. |
| `C_wave.py` | C | **The wave equation.** The asserted stages returned exactly; leapfrog at Courant number one in exact arithmetic as an independent route; the law at 444,064 contents and stages; no constant left free; the capacity bound; the substrate speed decided exactly; d'Alembert's continuum, leapfrog and Runge–Kutta measured against the finite answer. |
| `D_elliptic.py` | D | **Laplace's and Poisson's equations.** The law at every interior content; exact elimination and the closed form per content as independent routes; the same at every stage, and the only such configuration; the capacity bound; Green's function, Jacobi, Gauss–Seidel, over-relaxation and the tridiagonal solve measured against the finite answer. |
| `E_heat.py` | E | **The heat equation.** Exact stage-by-stage exchange as an independent route; the total kept; the capacity bound; a reading taken as a boundary reads on as the first does; the parity chains never mix; Fourier's continuum, the forward-time scheme and Crank–Nicolson measured against the finite answer, with the continuum's departure accounted mode by mode. |
| `F_viscous.py` | F | **Viscous Burgers.** Exact exchange and the ratio as an independent route; the relation among the ratios from both sides; the bounds; a count that is not positive refused; the Hopf–Cole continuum and two grid schemes measured against the finite answer; each viscosity its own assertion, read against the inviscid answer. |
| `G_challenge.py` | G | **The withdrawal challenge.** The continuum ledger: what each classical resolution cannot stand without. Twenty-three moves that try to keep the continuum, run in exact arithmetic: each fails, depends on a parameter the problem does not fix, or becomes the reading. The rules the equations do not supply, and the truncations inside this archive's own classical references. |
| `J_worked_examples.py` | J | **The worked examples of the paper.** Each of the six worked examples of The Method confirmed by three routes that share no code; every stated intermediate number and operation count checked; one fault per example caught. |
| `H_mutation_audit.py` | H | **The audit of A–G and J.** Sixty-five faults injected one at a time, each of which must be caught by a named protocol; every protocol shown to refuse an empty workload; every log shown identical across hash seeds. |

## 6. Current verdicts

```
APPENDIX A      52 checks pass
APPENDIX B      20 checks pass
APPENDIX C      36 checks pass
APPENDIX D      19 checks pass
APPENDIX E      24 checks pass
APPENDIX F      21 checks pass
APPENDIX G      30 checks pass
APPENDIX J      32 checks pass
APPENDIX H      25 checks pass
               259 total
```

Full output for each is in `Experiment Logs/`.

## 7. Falsifiability

The paper states its failure modes explicitly, each targeting a distinct item of its dependency chain and each tested by a named protocol here. Failure of any protocol in Appendices A–G or J is a direct refutation, and this archive exists so that the attempt costs one command.

One standing criterion of the framework belongs here, because this is where it would fail first. Relational Lysis is primitive and the classical methods are downstream projections of it, so a relational resolution can never cost more than its own projection at the same resolution. Should a classical method be shown to beat the boundary reading on some assertion, the conclusion is that the asserted boundary was incomplete — not that the framework is wrong.

## 8. Citation

If you use this work, please cite the paper rather than the repository.

## 9. License

See `LICENSE`.
