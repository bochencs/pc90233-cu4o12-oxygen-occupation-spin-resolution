# Resolving the doped spin by the parent oxygen occupation on Cu₄O₁₂

## Theorem

For the open cluster and filters of PC-90233 the least separation in holes satisfies
\[
\boxed{0.0047\ \leq\ \delta\ \leq\ 0.00499606822163}.
\]
In fact every class A parent has \(N_p>0.7640\) and every class B parent has \(N_p<0.7593\).

All decimals in bounds denote rationals. The proof has two finite computations. A common subspace at the vertices gives uniform eigenvalue counts by convexity. On parameter cells, polynomial trial vectors then give energy enclosures with error quadratic in the residual norm. Preserving the *same polynomial variables* in all energies allows cancellation in the magnetic filter. The resulting exclusions are integer inequalities.

## Hamiltonian and measurements

Take the four sites \(\{0,2\}^2\) and the twelve distinct nearest neighbors as Cu and O, respectively. For each Cu put \(s_j=-x_j-y_j\) for the displacement to each neighboring oxygen. The one-body matrix has real symmetric edges \(1.335s_j\) incident to Cu, and \(-0.680s_js_k\) or \(0.126s_js_k\) between oxygens at perpendicular or opposite displacements about the same Cu. Include the diagonal \(-(U+d)\) on Cu. Sum the action of this matrix over the holes, without changing spin. Add the diagonal
\[
U\,D_{\rm Cu}+U_pD_{\rm O}+V\sum_{i\sim j} n_i n_j,
\]
where \(D\) counts double occupations of the indicated species and the sum is over incident Cu–O pairs. Throughout, energies are in eV and the same parameters apply at each filling. The physical domain is
\[
5.63099\le U\le6.70993,\quad -0.541\le d\le2.579-0.39U,\quad
0\le U_p\le5,\quad 0\le V\le1.5.
\]

Write \(E_n\) for the lowest energy and \(E_n(s)\) for its spin-restricted counterpart. In the parent projection \(M=0\), let \(y\) be the first six eigenvalues in increasing order with multiplicity. Subtracting the first energy changes only the intercept in the fit. The specified design, its least-squares map and its two output rows are
\[
 A=\frac1{16}
 \begin{pmatrix}
16&-32&8&13\\16&-16&8&-7\\16&0&-24&-3\\
16&0&-8&1\\16&0&-8&1\\16&16&8&1
\end{pmatrix},\qquad
T=(A^tA)^{-1}A^t,
\]
\[
 L=590\begin{pmatrix}0&4&-12&-1\\0&4&-8&0\end{pmatrix}T
 =
\frac12\begin{pmatrix}
-2065&-3540&5605&1475&1475&-2950\\
-1180&-3540&3540&1180&1180&-1180
\end{pmatrix}.
\]
These identities follow by inserting the six labels and multiplying the displayed matrices. In particular the second equality can be checked by rational elimination. The parent must have a singlet ground state isolated by at least \(0.05\), \(\|(I-AT)y\|_2\le0.0005\sqrt6\), and \(|Ly-(292,314)^t|\le0.01\) componentwise. The curvature \(E_5+E_3-2E_4\) must belong to \([2.39,2.41]\). The five-hole ground spin must be \(1/2\) in A or \(3/2\) in B, with energy at least \(0.0055\) below both other spin minima. The observable \(N_p\) is the expectation of the total oxygen number in the parent ground state.

Let \(H_n\) be the Hamiltonian in the smallest nonnegative spin projection, and denote its ordered eigenvalues with multiplicity by \(\lambda_{n,i}\), starting at one. The program `verify_pc90233.py` implements the finite integer checks below. It extends the free-orbital inertia test of Jiewen Wang, [*An integer spectral check for the oxygen-occupation witnesses*](https://github.com/wjw12/openrsi-cu4o12/blob/17b476ab2a958f001564f6b06419c5005409b949/certificate.md), revision `17b476ab2a958f001564f6b06419c5005409b949`, to a simultaneous lift at the vertices of a polytope. The witness parameters and spectral margins used here are different.

## Spectral cuts and upper bound

Write \(D_0=U+d\). Throughout the full parameter domain,
\[
\lambda_{4,6}< b_4=-4.51+0.608(D_0-6)+0.227(V-0.75)-4D_0,
\qquad \lambda_{4,7}> c_4=b_4+0.8 .
\]

Use the coordinates
\[
u=U-6,\quad w=U_p,\quad h=D_0-6.08+0.20w-0.04u,\quad
j=V-0.18-0.13w+0.33u .
\]
On the entire auxiliary box
\[
(u,w,h,j)\in[-0.37,0.71]\times[0,5]\times[-0.09,0.09]\times[-0.07,0.09],
\]
including points with negative \(V\), set
\[
\begin{aligned}
c_3&=-4.1075-0.0174u-0.0988w+0.6383h+0.1251j-3D_0,\\
c_5&=-3.2903-0.0435u-0.0858w+1.3379h+1.1525j-5D_0.
\end{aligned}
\]
For \((n,k)=(3,2),(5,3)\) one has
\[
\lambda_{n,k}< b_n=c_n-0.03,\qquad \lambda_{n,k+1}>c_n.
\]
The auxiliary box need not contain the full domain.

In addition the following pair is feasible.

| Class | \(d\) | \(U\) | \(U_p\) | \(V\) |
|---|---:|---:|---:|---:|
| A | −0.04046602394704 | 5.88855819878823 | 1.08821910866585 | 0.35027227791963 |
| B | −0.541 | 6.53737931906926 | 0.45749599652214 | 0.06392540126166 |

The oxygen expectations are within \(10^{-8}\) holes of 0.76417055806435 and 0.75917450984272, respectively. Consequently
\[
\delta\le 0.00499606822163 .
\]

## Basis and inertia test

Use products of spin-up and spin-down determinants with \(a=\lceil n/2\rceil\) up and \(b=\lfloor n/2\rfloor\) down holes. All up orbitals precede the down orbitals. The matrix sizes for \(n=3,4,5\) are 1920, 14400 and 67200. Insertion at site \(i\) in one spin string has sign \((-1)^{\#\{j<i:\,j\text{ occupied}\}}\), and gives zero at an occupied site. Multiplying an insertion by the transpose of the other insertion gives the signed hop. In the down sector the two additional signs from the up string cancel. There are 16 incident, 16 perpendicular and 8 collinear edges with the signs specified in the question. Number operators and density products are diagonal. The spin raising matrix \(R\) is the sum over sites of up insertion times down deletion, up to the common sign \((-1)^a\). The Hamiltonian is invariant under uniform spin rotations because the hopping contracts the spin index and the interactions depend only on total site densities, including \(n_{i\uparrow}n_{i\downarrow}=n_i(n_i-1)/2\).
For clarity, write \(Z=(N_\uparrow-N_\downarrow)/2\), \(S_+\) for the physical raising operator and \(S_-=S_+^*\). The operators are sums of single-site spin matrices, acting trivially on empty and doubly occupied sites. Thus \([Z,S_\pm]=\pm S_\pm\) and \([S_+,S_-]=2Z\), by the two-by-two identities on a singly occupied site and commutation between sites. In an energy eigenspace take a highest-weight vector \(v\) of weight \(s\), so \(S_+v=0\). Commuting past \(j\) lowering operations gives
\[
 S_+ S_-^jv=j(2s-j+1)S_-^{j-1}v .
\]
This follows by summing \(2(s-i)\) over \(0\le i<j\). Taking norms recursively gives one state at each weight from \(s\) to \(-s\) and zero at the next lowering. The orthogonal complement of this chain is invariant by adjointness, so iteration decomposes the whole energy eigenspace. Each spin multiplet contributes once at \(M=(a-b)/2\). There \(R^t R=S_-S_+\) has eigenvalue \((s-M)(s+M+1)\).

The following test counts negative eigenvalues of
\[
A=H_n-\mu I+3FF^t .
\]
For the two witnesses \(F\) has no columns. For a polytope \(F\) has \(k\) columns and is fixed across its vertices. Put \(K\) equal to the free Hamiltonian with the Cu level included. Let \(d_*\) be the smallest diagonal entry of \(H_n-K\), which can have either sign. The first five one-body eigenvalues have certified lower bounds \(l_i\) in increasing order. To check the bound at index \(i\), count at most \(i-1\) negatives after subtracting \(l_i I\). The count uses the signs of successive leading determinants, including the empty determinant 1. No determinant vanishes in this test. Indeed the pivots of symmetric elimination are the ratios of consecutive determinants by block elimination, and congruence preserves inertia. The exact integer implementation at step \(i\) stores the trailing Schur complement times the previous leading determinant. Multiplying by its current pivot entry, subtracting the outer product of the pivot column and row and dividing by the previous leading determinant maintains this invariant.

Let \(P\) project onto the determinants formed using the lowest four spatial orbitals only. Its rank is \(r=\binom4a\binom4b\). Define
\[
l=\sum_{i=1}^a l_i+\sum_{i=1}^b l_i,\qquad H_*=l-l_a+l_5.
\]
Then \(K\ge lI\), and \(K\ge H_* I\) on the invariant complement of \(P\), since at least one occupied orbital then lies beyond the fourth. The checks give \(l+d_*-\mu\ge-5\) and \(H_*+d_*-\mu\ge 1.5\).

The code constructs a trial matrix \(Q\) with \(r\) columns. All operator norms below are induced by Euclidean norms unless otherwise specified. The checks give \(\|Q^tQ-I\|\le 0.001\) by maximum absolute row sum. The Frobenius norm of \(KQ-Q\operatorname{diag}(v_i)\) is below 0.011 with all \(v_i\le H_*-1\). Projecting each residual onto the free complement gives \(\|(I-P)Q\|\le0.011\), hence \(PQ\) maps onto the range of \(P\) with least singular value squared at least \(0.999-0.011^2\). For any vector \(y\), use
\[
\|Q^ty\|^2\ge 0.9\|Q^tPy\|^2-9\|Q^t(I-P)y\|^2,
\]
which follows by completing a square. Therefore
\[
B=A+8QQ^t\ge [-5+7.2(0.999-0.011^2)]P+
[1.5-72(0.011)^2](I-P)\ge I .
\]
Eliminating either diagonal block of the symmetric matrix with diagonal blocks \(B,I\) and upper right block \(\sqrt8 Q\) identifies the negative and zero inertia counts of \(A\) with those of \(I-8Q^tB^{-1}Q\).

Let \(X\) be a trial inverse applied to \(Q\), with \(\|X\|_F<4\). The computed residual \(T\) has Frobenius norm less than 0.01 and differs from \(T_*=Q-BX\) by at most \(\epsilon=0.000156\) in Frobenius norm. Expanding \((BX+T_*)^t B^{-1}(BX+T_*)\) gives
\[
Q^t B^{-1}Q=Q^tX+X^t T_*+T_*^t B^{-1}T_*.
\]
The difference between the small Schur complement and \(I-8\operatorname{sym}(Q^tX+X^tT)\) has norm at most \(8(4\epsilon+(0.01+\epsilon)^2)<0.006\), where symmetrization takes the arithmetic mean with the transpose. The two exact counts shifted by \(\pm0.006 I\) agree. Thus the common count is exact and zero is excluded.

## Interpolation of the spectral cuts

For \(n=4\), take the 16 vertices obtained by choosing each endpoint of \(U,U_p,V\) and then either \(-0.541\) or \(2.579-0.39U\) for \(d\). Their convex hull is the full domain. Indeed interpolate \(U\) between its endpoints, then use the same fractional position between the lower and upper affine bounds for \(d\) at both endpoints. The remaining two directions interpolate independently. For odd \(n\) take the 16 vertices of the auxiliary box. Select a single trial matrix \(F\) of \(k\) columns per filling from the low eigenspace at \((d,U,U_p,V)=(0,6,2.5,0.75)\) for \(n=4\), and at \((u,w,h,j)=(0.17,2.25,0,0.01)\) otherwise, rounded as below. Its Gram matrix has error less than 0.001 from identity in maximum absolute row sum.

At all 48 vertices the checks give
\[
-F^t(H_n-b_n I)F\succ 0,\qquad H_n-c_n I+3FF^t\succ0.
\]
The first test uses direct small-matrix inertia and the second uses the preceding lifted test with zero negatives. Both inequalities persist under convex combinations as matrix entries are affine and \(F\) is fixed. Applying the minimum-maximum characterization on the range of \(F\) and on its orthogonal complement proves the asserted bounds. The fixed trial space is essential to this argument.

## Verification of the feasible pair

For each witness the table lists the cut, exact number of levels below it and twice the spin of these levels in energy order.

| Class | Holes | Cut (eV) | Count | Twice spin |
|---|---:|---:|---:|---|
| A | 3 | −21.7556 | 2 | 1, 1 |
| A | 4 | −27.0801 | 6 | 0, 2, 0, 2, 2, 4 |
| A | 5 | −32.6120 | 3 | 1, 1, 3 |
| B | 3 | −22.1557 | 2 | 1, 1 |
| B | 4 | −27.6277 | 6 | 0, 2, 0, 2, 2, 4 |
| B | 5 | −33.3372 | 3 | 3, 1, 1 |

The inertia test supplies the counts. For the spin assignments and energy bounds take the trial columns \(v_j\) with ordered energy centers \(E_j\) and spins \(s_j\) in the program. Each energy residual is less than \(10^{-10}\) eV and each spin residual for \(R^tR\) is below \(10^{-6}\). The coarsened trial matrix has Gram error below 0.001 and differs from the fine matrix in Frobenius norm by at most \(\sqrt{67200\cdot6}\,10^{-7}\), so the fine matrix has least singular value above 0.999. Project each column onto the simultaneous spectral subspace of spin \(s_j\) and energy within \(8\cdot 10^{-10}\) eV of \(E_j\). The discarded norm is at most \(1/8+10^{-6}\) by the residual bounds and the unit minimum separation of distinct spin eigenvalues. The total change in Frobenius norm is less than 0.31. The projected vectors therefore remain independent. Their bands are below the cut and the exact inertia count shows that they span all levels below it. For each \(j\), the first \(j\) projected vectors give at least \(j\) levels no higher than \(E_j+8\cdot10^{-10}\). The last \(k-j+1\) give as many levels no lower than \(E_j-8\cdot10^{-10}\) within the counted band of size \(k\). This bounds each sorted energy error by \(8\cdot10^{-10}\) eV. Columns in distinct spin groups have disjoint energy bands in the computed data.

The magnetic filter annihilates constant shifts, and each row has absolute sum below 10000 meV/eV. The absolute deviations of the two filtered centers from their targets are below 0.0099901 meV, leaving room for at most 0.000008 meV from energy errors. Orthogonal projection onto the residual space is contractive, so the RMS residual is below \(0.000499+8\cdot10^{-10}\) eV. The center curvature differs from 2400 by less than 9.99999 meV, with an additional error of at most 0.0000032 meV. The center gap to the first competing spin exceeds 5.500008 meV, with at most 0.0000016 meV error. All spin-5/2 levels are above the cut, which exceeds the estimated five-hole minimum by more than 6 meV. The first four-hole gap exceeds 0.1 eV, and the ground state is a singlet.

For the normalized first four-hole trial column the norm outside the ground line is at most \(10^{-10}/(0.999\cdot0.1)\). If this leakage is \(\eta\), the difference of the two rank-one projectors has eigenvalues \(\pm\eta\) on their joint span by direct diagonalization. The expectation error for the oxygen number is therefore at most \(4\eta\), since its spectrum lies in \([0,4]\). The program evaluates the normalized expectation as an exact ratio and rounds down in units of \(10^{-14}\). The rounded value differs from the displayed center by at most \(10^{-12}\). These errors fit inside the claimed radius.

## Exact arithmetic bounds

The scales for stored integers are \(D=10^7\) for \(Q,X,F,T\), and \(S=D^2\) for Hamiltonians, energy centers and fine trial vectors. Eigensolvers and iterative inverse solves supply proposals only. All validating inequalities use integer or rational arithmetic. The following bounds control the large products.

* There are at most 67200 rows, 36 free trial columns and 6 lifted columns. Coarse matrix entries have absolute value at most \(D\), hence a Gram or cross product has absolute sum at most \(67200D^2=6.72\cdot10^{18}\). Sums of squared inverse or residual columns are accumulated by column and combined with unbounded integers. Parameter magnitudes are below 7 eV, density coefficients are at most 25 and there are at most 100 hopping terms per row. Constructing the integer Hamiltonians and calculating their row sums thus fits signed 64-bit arithmetic. The shifted Hamiltonians used in large matrix products have absolute row sums at most \(100S\) and at most 100 entries per row.
* For a stored sparse matrix \(M=DL+R_0\) and a stored fine matrix \(Y=Dx+y\) use remainders between 0 and \(D-1\). Then \(\lfloor MY/S\rfloor=Lx+\lfloor(Ly+R_0x+\lfloor R_0y/D\rfloor)/D\rfloor\) entrywise. The absolute row sums of \(L,R_0\) are at most \(100D+100,100D\), respectively. Each factor on the right in \(x,y\) is at most \(D\) in absolute value. All products fit signed 64 bits. The free residual uses the simpler split for a coarse vector, with entrywise flooring error below \(1/S\), so its norm check of 0.01 implies the stated 0.011. Fine energy residuals are rounded outward by one unit after taking absolute values. Their stored magnitudes are below \(10^6\), and the spin residual magnitudes are below \(10^7\). The raising and lowering matrices have at most five entries per row. Hence these products and the sums of residual squares fit as well.
* For the inverse residual let \(P_0=Q^tX,W_0=F^tX\) denote products of the stored integers, each entry checked to be at most \(4S\) in absolute value. The integer form of \(BX\) is rounded down in units of \(1/D\) by taking
\[
\left\lfloor\frac{LX+8Q\lfloor P_0/D\rfloor+3F\lfloor W_0/D\rfloor+
\lfloor(R_0X+8Q(P_0\bmod D)+3F(W_0\bmod D))/D\rfloor}{D}\right\rfloor,
\]
where \(M=S(H_n-\mu I)\). The two lift terms together cost at most \(4(8\cdot36+3\cdot6)D^2\) before the outer division, and the corresponding remainder terms at most \((8\cdot36+3\cdot6)D^2\) before the inner division. This leaves ample signed 64-bit range. The residual error is at most \(\sqrt{67200\cdot36}/D<0.000156\). Stored \(T\) entries have absolute value below \(10^5\), so each \(X^tT\) entry has magnitude at most \(6.72\cdot10^{16}\), also permitting the small symmetric matrix assembly.
* For the direct compression test form \(W=F^t\lfloor M(FD)/S\rfloor\) using the stored \(F\), \(M=S(H_n-b_n I)\), and unbounded integers for the outer multiplication. The error from the exact unrounded product is bounded entrywise by the row count times \(D\). The error in \(W+W^t\) has operator norm at most twice the column count times that entry bound, hence at most \(172800D\) for four holes or \(403200D\) for odd fillings. The negative of the symmetrized sum remains positive definite after subtracting this margin times identity. All determinant updates, occupation ratios and filter calculations use arbitrary precision.


## Trial spaces with definite spatial symmetry and spin

Write \(X,Y,D'\) for reflections in \(x=1,y=1,x=y\). On the one-particle space each reflection permutes the sites, with sign \(+1\) on Cu and sign \(s_j s_{gj}\) on O, using the reflected Cu for the second sign. This is well defined at a shared oxygen because both signs reverse together when one switches the incident Cu. Composition gives the group law by cancellation of the intermediate sign. Each hopping transforms into its reflected hopping, and the diagonal interactions are invariant. On determinants the action includes the permutation sign for restoring orbital order. These signed orthogonal operators commute with the Hamiltonian and with \(R^tR\). Also \(X,Y\) commute, and \(D'\) interchanges them.

Use the following invariant spaces, numbered for reference to the verifier. A blank diagonal-reflection constraint means the full space with the specified \(X,Y\) signs. The last column is the eigenvalue of \(R^tR\).

| Index | Holes | \(X\) | \(Y\) | \(D'\) | Spin eigenvalue of \(R^tR\) |
|---:|---:|:---:|:---:|:---:|---:|
| 0 | 4 | + | + | − | 0 |
| 1 | 4 | − | − | − | 2 |
| 2 | 4 | + | + | + | 0 |
| 3 | 4 | + | − | | 2 |
| 4 | 4 | + | + | − | 6 |
| 5 | 3 | + | − | | 0 |
| 6 | 5 | + | − | | 0 |
| 7 | 5 | − | − | − | 3 |

Within each filling the spaces are mutually orthogonal by at least one self-adjoint symmetry. For each mixed-sign row, reflection by \(D'\) gives an orthogonal extra copy with identical spectrum. Thus the rows, including these copies, number exactly 6, 2 and 3 for fillings 4, 3 and 5. At a physical point where the relevant cuts apply, it suffices to exhibit in each row a vector of Rayleigh quotient below \(c_n\). The invariant spaces then have at least one such eigenvalue each. The total count forces precisely one per row and no others below the cut. In particular in the auxiliary box the five-hole competitors in rows 6 and 7 are the doublet and quartet minima.

For construction, apply the factors \(I\pm X,I\pm Y\) to the determinant basis, followed when indicated by \(I\pm D'\). The equal-sign product in the first two factors commutes with \(D'\). Nonzero columns are signed orbit sums with a common absolute value on their supports, since all group elements reaching a given member differ by stabilizers. Keep one per orbit and replace each nonzero entry by its sign. Call the resulting matrix \(B\), with \(B^t B=\operatorname{diag}(m)\). The verifier checks this identity, the prescribed reflections and the intertwining identities
\[
 H B=B\widehat H,\qquad R^t R B=B\widehat S.
\]
It does so separately for the hopping and all four diagonal coefficients. Here the restricted operators are computed by multiplying on the left by \(\operatorname{diag}(m)^{-1}B^t\). The entries \(m_i\) are between 1 and 8. The inherited squared norm is \(\sum_i m_i|v_i|^2\).

To impose spin eigenvalue \(s_*\), multiply each proposed integer column by \(\prod_{a\ne s_*}(\widehat S-aI)\), taking \(a\) in \(\{0,3\},\{0,2,6\},\{0,3,8\}\) respectively for 3, 4, 5 holes. The program checks the eigenvalue identity exactly. Completeness of a proposed basis or convergence of an iteration is unnecessary for these tests.

## Polynomial eigenvalue and occupation enclosures

Every cell has coordinates \(x\in[-1,1]^4\), with the physical or auxiliary parameters given by its center plus its coordinate radii times \(x\). Put \(P_*=10^6,\ V_*=10^{11},\ F_*=10^{14}\). The entries of \(P_*\widehat H(x)\) are affine polynomials with integer coefficients. For each symmetry row use an integer vector polynomial \(W(x)\) of total degree at most three in the four variables. The trial vector is \(BW/V_*\). The coefficients are proposed by solving the formal power-series eigenvector equation through order three around the cell center, rounding and projecting to spin as above. Only the following a posteriori checks matter.

For a scalar polynomial let \(|q|_\Sigma\) be the sum of absolute coefficients. Form
\[
 g=\langle W,W\rangle_m,\qquad
 h_E=\langle W,P_*\widehat H W\rangle_m,\qquad
 g_-=2g(0)-|g|_\Sigma>0.95V_*^2.
\]
Then \(g(x)\ge g_-\). The Rayleigh quotient is \(m_E=h_E/(P_*g)\). For the parent in row 0 also use \(h_O=\langle W,(4-N_{\rm Cu})W\rangle_m\), where \(N_{\rm Cu}\) denotes the diagonal Cu hole count. The trial expectation is \(h_O/g\).

In either division \(h/(dg)\), with \(d=P_*\) or 1, compute a degree-six integer polynomial \(p\) and a radius \(r\) such that
\[
 \left|\frac{h}{dg}-\frac{p}{F_*}\right|\le\frac{r}{F_*}.
\]
Start with \(F_*h\) and cancel monomials in order of increasing degree through degree six, using the nearest integer multiple of \(dg(0)\) for each coefficient. Subtract the corresponding monomial times \(dg\) times this integer. The remaining coefficient at that monomial has magnitude at most \(dg(0)/2\), and later steps do not change it. The verifier drops it and charges \(dg(0)\) instead. For the remaining higher degrees take the sum of absolute coefficients. Divide the total charge by \(dg_-\) and round up to get \(r\). This bounds all omitted terms, including degrees above six. There are 35 monomials through degree three and 210 through degree six by stars and bars.

Write \(p_E,r_E\) for the energy division. Compute
\[
 G=(F_*c_n-p_E)(0)-\sum_{\alpha\ne0}|[x^\alpha](F_*c_n-p_E)|-r_E>0.
\]
Thus \(c_n-m_E\ge G/F_*\). This proves the required sub-cut Rayleigh inequalities simultaneously in all rows, so the eigenvalue count argument applies. On any cell that extends past the physical domain the spectral conclusions are used only on its physical intersection.

Let \(z\) be the truncation of \(p_E/F_*\) at total degree three. The integer residual computation below gives
\[
 \|(P_*\widehat H-P_* z)W\|_m\le \rho .
\]
For the normalized trial vector the variance \(\sigma^2\) of \(H_n\) is at most \(\rho^2/(P_*^2g_-)\), since the mean minimizes the second moment about a shift. If \(\lambda\) is the unique eigenvalue below \(c_n\) in this space, each eigenvalue \(t\) in it satisfies \((t-\lambda)(t-c_n)\ge0\). Taking the trial expectation gives
\[
 0\le(m_E-\lambda)(c_n-m_E)\le\sigma^2.
\]
Consequently the polynomial \(p_E/F_*\) encloses \(\lambda\) with absolute radius
\[
 \frac1{F_*}\left(r_E+
 \left\lceil\frac{F_*^2\rho^2}{Gg_-P_*^2}\right\rceil\right).
\]
In row 0 the norm of the normalized vector outside the low line is at most \(\sigma/(c_4-m_E)\), by expanding the variance in the eigenbasis. The expectation error has the additional factor 4 proved above. Since \(4/\sqrt{0.95}<5\), the radius in units of \(1/F_*\) for the oxygen expectation on this line is
\[
 r_O+\left\lceil\frac{5F_*^2\rho}{G P_* V_*}\right\rceil .
\]

### Integer implementation of polynomial errors

The verifier forms the coefficients of \(P_*\widehat H W\) by sparse products and diagonal scalings. It checks the product of the maximum absolute row sum and the maximum entry magnitude against \(2^{63}\) before multiplication. The symmetry restrictions use only signed permutations, orbit columns with at most eight entries, integral hoppings scaled by 1000 and the raising matrices above. Their unscaled construction has absolute row sums bounded by \(8\cdot100\cdot1335\) for the compressed hopping and \(8\cdot5^2\) for the spin product. The affine diagonal uses parameters of magnitude below 10 and density coefficients of magnitude at most 25. The trial coefficients have magnitude at most \(V_*\).

For scalar products the left rows have entries bounded in magnitude by \(8V_*<P_*^2\). Split them in two base-\(P_*\) digits and the right rows in three, using a signed leading digit. The digit bounds checked on the two sides are \(P_*,8P_*\), so each product sum has magnitude at most \(67200\cdot8P_*^2<2^{63}\). Recombination, coefficient convolution and division use unbounded integers.

The residual computation rounds the 35 coefficients of \(z\) to multiples of \(10^{-10}\) with individual error at most \(10^{-10}\). The sum of weighted norms of the vector coefficients is checked below \(2V_*\), hence a charge of \(35\cdot 2\lceil P_*V_*/10^{10}\rceil\) covers this rounding. Each rounded coefficient times \(P_*\) has the form \(a+b/10000\) with \(a,b\in\mathbb Z\) and \(|b|\le5000\). The code multiplies by \(a\) exactly and floors the product with \(b/10000\) componentwise. For each of 210 output coefficients at most 35 such floors occur. Their total norm error is at most \(210\cdot35\cdot260\), since \(\sqrt{67200}<260\). The program checks \((|a|+1)\max|W_{\alpha i}|<2^{63}\) for each multiplication, and checks sums of magnitudes before addition.

For any stored vector \(q\) set \(s=1+\lfloor\max|q_i|/10^7\rfloor\). After checking the addition for upward rounding, put \(u_i=\lceil|q_i|/s\rceil\). Then \(\|q\|_m\le s(1+\lfloor\sqrt{\sum_i m_i u_i^2}\rfloor)\), with the sum at most \(67200\cdot10^{14}\). A zero vector contributes zero. The sum of these bounds over the computed residual coefficients plus the two rounding charges is \(\rho\), by the triangle inequality on the unit cube.

## Exclusion of the bad parameter sets

We describe the finite tests in \(\texttt{prove}\) and \(\texttt{exclude}\). Each test rules out simultaneous necessary inequalities on a *closed* cell. The parameters in one cell are common to all its polynomials. Every scalar is represented by a polynomial and an absolute radius, both in units \(1/F_*\). Addition adds the radii, and multiplying by a scalar multiplies the radius by its absolute value. To require nonnegativity of a represented function, add its radius to the constant coefficient and require the resulting polynomial to be nonnegative. This is a relaxation.

**Cell exclusion.** Suppose the resulting polynomials are \(q_i\). A row with constant term plus the sum of the absolute nonconstant coefficients strictly negative proves exclusion. A row whose constant term is at least that sum can be deleted. For each remaining row form an affine upper bound \(a_i(x)\) by adding the absolute sum of all terms of degree at least two to the constant and retaining the linear part. The second exclusion test uses nonnegative integers \(k_i\). Writing
\[
 \sum_i k_i a_i(x)=b+\sum_{\nu=1}^4 d_\nu x_\nu,
\]
it requires \(b+\sum_\nu|d_\nu|<0\). Indeed, at any feasible point every affine upper bound would be nonnegative, contradicting this strictly negative upper bound on their combination. Linear programming merely proposes the integers, and the inequality is checked exactly.

When neither test proves exclusion, choose an axis \(\nu\) and substitute \(x_\nu=(y_\nu\pm1)/2\) in every remaining polynomial. This covers both halves including their common boundary. The degree bound six permits the binomial expansion with common denominator 64. Round each of the 210 coefficients down to an integer and add 210 to the constant. Since every monomial has magnitude at most one, the rounded polynomial is an upper bound on the exact substituted polynomial. Thus exclusion in both children proves exclusion in the parent. All polynomial substitutions and tests use arbitrary precision integers. The verifier returns failure if a required branch cannot be closed within 24 splits along a path.

**Ordering.** Write \(e_i\) for the energy in row \(i\) of the symmetry table, for the remainder of this proof. Consider all permutations of \(e_0,\ldots,e_4\), duplicating \(e_3\) consecutively. Every possible sorted six-vector is obtained in this way, since ties may be interchanged. Skip an ordering only when the upper bound for an adjacent difference (later minus earlier) is negative. In each remaining ordering require all adjacent differences nonnegative, both output intervals for \(Ly\), and the physical inequalities. No assumed ordering of the middle levels enters the proof. The RMS and parent isolation conditions can be omitted from the exclusions because dropping requirements enlarges the sets.

**First covering.** Use coordinates \((D_0,U,w,V)\) and the following Cartesian grid of closed cells.

| Coordinate | Left endpoint | Cell width | Number |
|---|---:|---:|---:|
| \(D_0\) | 5.08 | 0.4 | 4 |
| \(U\) | 5.63 | 0.54 | 2 |
| \(w\) | 0 | 1.25 | 4 |
| \(V\) | 0 | 0.5 | 3 |

Indeed \(5.08999\le D_0\le2.579+0.61(6.70993)=6.6720573\). In each of these 96 cells separately append each one of the four bad inequalities
\[
 h\ge0.09,\qquad h\le-0.09,\qquad j\ge0.09,\qquad j\le-0.07 .
\]
The remaining auxiliary conditions on \(u,w\) follow directly from the physical domain. A cell that already violates a physical inequality or is entirely inside the auxiliary box needs no further test. All other tests give exclusion. Hence all models under consideration lie in the auxiliary box.

**Second covering.** Use coordinates \((u,w,h,j)\) on the auxiliary box. Divide each of \(u,w\) into four equal closed intervals, of lengths 0.27 and 1.25 respectively, leaving the other two intervals whole. Use the physical inequalities again. In each of these 16 cells the first set of tests excludes all feasible orderings with first row other than 0. For all remaining orderings take \(i=6,7\) in turn and append
\[
 e_{13-i}-e_i\ge0.0055,\qquad
 2.39\le e_i+e_5-2e_0\le2.41.
\]
Here \(e_5\) is the three-hole minimum. For \(i=6\) append \(N_p\le0.7640\), and for \(i=7\) append \(N_p\ge0.7593\), using the row 0 occupation enclosure. These are necessary conditions for a violation in class A and class B, respectively. Every such system is excluded.

The finite computations above can be reproduced by running

    python3 -I -B verify_pc90233.py

with NumPy, SciPy and SymPy. The checks consist of the six witness counts, the 48 vertex pairs of definiteness tests and the two complete coverings. The recorded covering run used 6436 calls to the cell exclusion routine, with 2237 terminations by a nonnegative linear combination. The count can depend on the proposals. Acceptance requires a strict integer certificate at every needed leaf.

## Conclusion

The two exclusions give \(N_p(A)-N_p(B)>0.7640-0.7593=0.0047\) for every feasible pair. Both classes are nonempty by the witnesses. They are compact because ordered eigenvalues and fixed-spin minima are continuous on the compact parameter domain, the constraints are closed, and the uniform parent gap preserves the ground line and its spin. More explicitly, along any convergent sequence of feasible parameters, a convergent subsequence of normalized singlet ground vectors has a singlet ground vector as limit. The gap makes its line unique. This also proves continuity of the oxygen expectation on the feasible set. Hence the minimum is attained. Together with the feasible pair this gives the stated enclosure, of width \(0.00029606822163\) hole.

Two closed intervals with common radius \(r\) intersect precisely when their centers differ by at most \(2r\). Attainment therefore makes the disjointness criterion exactly \(r<\delta/2\). The threshold lies in \([0.00235,0.002498034110815]\) hole.
