# Prior work and novelty check

Source: a web literature search (physics terms only), done for this project. **Most papers were seen only as abstracts or catalogue records** (Elsevier, APS and A&A full texts were not accessible). Items marked [unverified] come from background knowledge and were not confirmed in the search. Check every citation against the paper itself before using it.

## Already known

**HH as the cubic truncation of Toda, and HH ↔ Toda comparisons**
- **Contopoulos & Polymilis 1987.** "Approximations of the 3-particle Toda lattice", Physica D 24, 328–342. Taylor truncations of Toda up to order 10 (order 3 = HH). The 4th-order truncation "seems integrable"; higher orders show varying chaos.
  - This anticipates our truncation results (`toda_to_hh.md`: N = 4 regular up to E = 1).
  - Our "quartic term cancels the cubic-induced precession" ([twist.md](twist.md)) should be presented as an *explanation* of their finding.
- **Anonymous Physica D paper (1990).** "Orbital behaviour transition from the Hénon–Heiles to the three-particle Toda lattice Hamiltonian", DOI 10.1016/0167-2789(90)90047-S. An interpolation between HH and Toda, studying periodic orbits and Lyapunov exponents. Authors and abstract were not retrieved. It overlaps our mixing path (`toda_to_hh.md`).
- **Birol & Hacinliyan 1995.** "Approximately conserved quantity in the Hénon–Heiles problem", Phys. Rev. E 52, 4750. Relates HH's approximate integral to the Toda integrals (exact to 5th order, to 7th after averaging). This is the closest precedent for Toda as HH's reference system, though done by series expansion, not action–angle perturbation theory.
- **Yoshida 1988** [unverified]: no finite Taylor truncation of Toda is integrable.

**Toda action–angle variables and perturbation theory about Toda (for FPU, not HH)**
- **Ferguson, Flaschka & McLaughlin 1982.** J. Comput. Phys. 45, 157: numerical periodic-Toda actions; FPU as perturbed Toda.
- **The Benettin–Ponno school, and related work:**
  - Ponno et al. 2011, Chaos 21;
  - Benettin, Christodoulidi & Ponno 2013, J. Stat. Phys. 152;
  - Grava, Maspero, Mazzuca & Ponno 2020, CMP (arXiv:2001.08070);
  - Benettin & Ponno 2021 survey;
  - Christodoulidi & Efthymiopoulos 2019 ("first Toda integral");
  - Henrici & Kappeler 2008, CMP 278;
  - Goldfriend & Kurchan 2019, PRE 99, 022146;
  - Christodoulidi & Flach, arXiv:2511.08149.

  All of these choose the Toda parameters by Taylor (tangent) matching, not by fitting.

**Birkhoff–Gustavson normal form for HH (our oscillator baseline)**
- **Gustavson 1966**, AJ 71, 670 [unverified details].
- **Contopoulos et al. 2003**, J. Phys. A 36, and **Efthymiopoulos, Giorgilli & Contopoulos 2004**, J. Phys. A 37: optimal normalisation order.
- **Kaluza & Robnik 1992**: no sign of divergence below order 15 for HH (secondary source).
- **Contopoulos, Tzemos & Zanias**: arXiv:2501.08437 (2025), and arXiv:2601.14899 (J. Phys. A 58, 395701) on the 1:1 resonant case.

**Fitted (not Taylor-matched) integrable references, mostly galactic dynamics**
- **de Zeeuw & Lynden-Bell 1985**, MNRAS 215, 713: best approximate quadratic integrals (fitted Stäckel potentials).
- **Kent & de Zeeuw 1991**: parameters fitted orbit by orbit.
- **Sanders 2012; Binney 2012** ("Stäckel fudge") [unverified].
- **Kaasalainen & Binney 1994**, PRL 73, 2377, and **Kaasalainen 1994**, MNRAS 268, 1041: perturbation theory, including resonant trapping, about a *fitted* integrable Hamiltonian. This is the closest conceptual precedent for our structural member.
- **Bienaymé & Traven 2013** (arXiv:1211.6306): numerically fitted approximate integrals, reportedly tested on Toda and HH. Whether it fits per energy was not confirmed.

**Resonance overlap**
- **Walker & Ford 1969**, Phys. Rev. 188, 416: overlap prediction for an HH-type model with 2:2 and 2:3 resonances.
- **Chirikov 1979**, Phys. Rep. 52; Lichtenberg & Lieberman.

## Appears new (medium confidence: full texts not seen)

- First-order and resonant (pendulum) perturbation theory about exact Toda tori for HH, benchmarked head to head against Gustavson orders 4–10 ([head_to_head.md](head_to_head.md)).
- The per-energy, least-squares-fitted Toda member κΦ_T(a·x) as the reference, with its 3–6× gain over Taylor-matched Toda and accuracy comparable to Gustavson order 8–10 ([better_reference.md](better_reference.md)). Present it as the Toda/HH analogue of fitted-integrable approaches (Stäckel fitting, Kaasalainen).
- A quantitative chaos-onset prediction for HH from Toda-based widths of the triple-orbit island and the 1/5 loop chain.
- The second-order correction to the (0,3) amplitude; the stable/unstable residue asymmetry from the action-dependent amplitude; the exclusion of the other rank-2 affine Toda systems by their linear frequency ratio.

## Biggest risks before claiming novelty

The full texts of **Contopoulos & Polymilis 1987** and the **1990 Physica D HH → Toda paper**. Either could contain a Toda-reference or interpolation analysis close to our perturbation theory or our chaos-onset prediction. Obtain both, and the Birol & Hacinliyan full text, through a library.
