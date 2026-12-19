# PC-90233: Resolving the Doped Spin Ambiguity by Parent Oxygen Occupation on $\mathrm{Cu}_4\mathrm{O}_{12}$

Complete computer-assisted mathematical proof, exact integer-arithmetic continuous covering verifier, and Lean 4.35.0 companion formalization for **PC-90233** (*Can the parent oxygen occupation resolve a doped spin ambiguity on $\mathrm{Cu}_4\mathrm{O}_{12}$?*).

## Main Result

For the 16-site open $\mathrm{Cu}_4\mathrm{O}_{12}$ cluster, parameter domain
$$5.63099 \le U \le 6.70993, \quad -0.541 \le d \le 2.579 - 0.39 U, \quad 0 \le U_p \le 5, \quad 0 \le V \le 1.5,$$
charge-curvature constraint $|1000(E_5 + E_3 - 2 E_4) - 2400| \le 10\text{ meV}$, four-hole singlet isolation $\ge 0.05\text{ eV}$, six-level magnetic filter constraints ($\text{RMS} \le 0.0005\text{ eV}$, outputs within $0.01\text{ meV}$ of $292$ and $314\text{ meV}$), and $5.5\text{ meV}$ five-hole spin gaps defining Class A (robust doublet $S = 1/2$) and Class B (robust quartet $S = 3/2$), the least separation $\delta = \min_{A, B} |N_p(A) - N_p(B)|$ in total parent oxygen hole occupation satisfies
$$0.0047 \le \delta \le 0.00499606822163\text{ holes per cluster}$$
(proved bracket width **`0.00029606822163`**, strictly below the required `0.001` hole):

- **Strict global separation (lower bound $\delta > 0.0047$)**: Every feasible Class A model satisfies $N_p(A) > 0.7640$ and every feasible Class B model satisfies $N_p(B) < 0.7593$, with $\delta$ attained by compactness and ground-projector continuity.
- **Certified feasible pair (upper bound $\delta \le 0.00499606822163$)**:
  - Class A: $(d, U, U_p, V) = (-0.04046602394704,\, 5.88855819878823,\, 1.08821910866585,\, 0.35027227791963)\text{ eV}$, $N_p(A) \in [0.76417054806435,\, 0.76417056806435]$.
  - Class B: $(d, U, U_p, V) = (-0.541,\, 6.53737931906926,\, 0.45749599652214,\, 0.06392540126166)\text{ eV}$, $N_p(B) \in [0.75917449984272,\, 0.75917451984272]$.
- **Measurement radius criterion**: Closed symmetric measurement intervals across Class A and Class B are guaranteed disjoint if and only if the common symmetric error radius satisfies $r < \delta / 2$, with $\delta / 2 \in [0.00235,\, 0.002498034110815]$ holes.

## Repository Contents

- [`PROOF.md`](PROOF.md): Complete self-contained mathematical and exact-arithmetic proof.
- [`verify_pc90233.py`](verify_pc90233.py): Standalone Python verifier reconstructing all operators from geometry and certifying all 6 witness inertia counts, 48 vertex definiteness lifts, and all `96 + 16 = 112` closed parameter cells using exact integer/rational arithmetic.
- [`PC90233.lean`](PC90233.lean): Lean 4.35.0 / Mathlib formalization of the orthonormal-eigenbasis Temple variance bound (`centered_sum`, `moment_shift`, `temple`) and four-coordinate positive-definite matrix cell interpolation (`positive_blend`, `positive_cell`), verified with `-DwarningAsError=true` and standard axioms `[propext, Classical.choice, Quot.sound]` only.
- [`check_lean.sh`](check_lean.sh), [`lakefile.toml`](lakefile.toml), [`lean-toolchain`](lean-toolchain), [`lake-manifest.json`](lake-manifest.json): Portable Lean 4.35.0 build configuration.
- [`outputs/verification_output.txt`](outputs/verification_output.txt): Recorded verification log.
- [`AI_TRAJECTORY.md`](AI_TRAJECTORY.md) & [`trace/session_trace.jsonl`](trace/session_trace.jsonl): Chronological session overview and redacted UTC event trajectory.
- [`SHA256SUMS.txt`](SHA256SUMS.txt): SHA-256 integrity manifest.

## Offline Reproduction

```sh
sh check_lean.sh
python3 -I -B verify_pc90233.py
shasum -a 256 -c SHA256SUMS.txt
```
