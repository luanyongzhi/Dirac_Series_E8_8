# The determinant test and the recovery of compact multiplicities

This note accompanies §5.3. All terms refer to a single group $L_J$ and one
fixed compact chamber. A row in `evidence/signs_proper85.csv.gz` has proper
**support**. The group is $G$ itself when the mask `J` equals 255. This
occurs in 7,842 of the 29,673 rows. All 169 rows of `signs_full85.csv.gz`
are computed in $G$.

## 1. Quantity being checked

In `windows.gz` the letter (`P` or `F`) and the value of `row` in the
corresponding CSV identify the record. After the width and the norm
allowance come two groups of five fields.

```text
kind row width D   h0 y0 d0 a0 c0   h1 y1 d1 a1 c1
```

The compact key is height, flag and canonical discrete weight. The two
integers at that key are the ordinary and corrected signed **standard**
coefficients. The corresponding CSV gives the actual highest weights in
the common chamber and the two multiplicities at the second weight.
The first has signature $(1,0)$ after normalization.

For a unitary irreducible module, the invariant form is definite up to
a common sign. By triangularity the signed and ordinary coefficients in
the same basis must then satisfy $c_i=\epsilon a_i$ for a single sign
$\epsilon$. The test in `src/restricted.py` is

$$
 \Delta=a_0c_1-c_0a_1\ne0.
$$

It uses neither an ordinary compact multiplicity nor a first disagreement.
The phase convention in §3 below is essential. Changing the overall sign
reverses the determinant and preserves its nonvanishing. Every archived
pair starts with $(a_0,c_0)=(1,1)$. The replay checks each determinant
before checking the multiplicities and reports the distribution in the
[README](README.md). A zero determinant would give no decision.

The ordinary computation and the computation of the invariant form use
different evaluations. For the latter evaluate the signature ring at
$s=-1$ and keep signs, including signs of virtual summands. At $s=1$
one obtains ordinary dimensions. Zero in either evaluation alone is
insufficient for dropping a term from the other calculation.

The mathematical inputs are the ordinary Hecke action of
[Lusztig and Vogan, §7.5](https://doi.org/10.1215/00127094-2644684),
the translation, character and signature results of
[Adams, van Leeuwen, Trapa and Vogan (ALTV), Chapters 15–21](https://doi.org/10.24033/ast.1119),
and the compact branching formulas of
[Vogan, Theorems 11.9 and 16.6](https://math.mit.edu/~dav/khatHOWE2.pdf).
We describe how the finite implementation uses them.

## 2. Regular columns and singular translation

Let $H_j=T_j+1$ be an ordinary Hecke operator and
$F_y=\sum_x P_{xy}(q)e_x$ the canonical column with leading coefficient
one. Write $q=v^2$. The degree of a proper entry is at most
$\lfloor(\ell_y-\ell_x-1)/2\rfloor$. With
$R_{xx}=(-1)^{\ell_x}$ the regular character matrix is $A=RPR$.
We include this sign before translating a standard row.

For a descent $b$ at $j$ the local $(1+q)$-eigenspace of $H_j$ has
basis vectors $e_b+\sum_{a\in D_j(b)}e_a$. The four lists of lower
indices are the lower complex partner, the empty list for compact
imaginary, the two inverse Cayley transforms for real type I, and the
one inverse transform for real type II. This follows by applying the
four local actions in `regular.hpp`. Every lower index has length
$\ell_b-1$. The eigenspace is stable under bar since bar sends
$T_j$ to its inverse. In the basis just described, normalized by
$v^{-\ell_b}$, bar is triangular with diagonal one. Descending in
length, the negative powers of each anti-invariant discrepancy give
the unique correction to make the vector invariant. Uniqueness of the
canonical basis in the full module identifies these vectors with
$v^{-\ell_b}F_b$. In particular the descent columns span this same
space. The triangular leading descent coordinates also give a basis
at $q=1$.

Let $C$ translate standards and let $B$ consist of indices with
no descent at a singular simple root. Identify these indices with
the singular block. Then $C_{*,B}=1$. At $q=1$ translation kills
irreducibles with such a descent (ALTV, Corollary 16.9). Applying
$CR$ to the displayed local basis gives

$$
 C_{*,b}=\sum_{a\in D_j(b)} C_{*,a}.
$$

This is `descend` in `character.hpp`. The local basis has no $q$
dependence. Hence $(CA)_{*,B^c}=0$ as polynomials. Writing $Q=A^{-1}$
and restricting $CAQ=C$ to columns in $B$ gives
$(CA)_{*,B}=(Q_{B,B})^{-1}$. By ALTV, Corollary 18.12, $Q_{B,B}$
is the singular multiplicity matrix. This explains why the same
translation procedure is valid at $-1$ and $1$.

### Length strips and separation of a pair

For a column of length $l$ keep the entire interval $[l-w,l]$.
Every generator changes length by at most one. Applying it to the
preceding column of length $l-1$ uses no source below $l-1-w$ for
a requested row. A subtracted column with top length $k$ can
contribute only if $k\ge l-w$. Its leading correction is read at
length $k$ in the preceding column. Its own strip includes every
required row since $k-w\le l-w$. Descending through the translation
relations never increases length. For each integral solve `mindepth`
scans **all** levels below the top input, including the rows outside
its known polynomial support, until it finds the first level admitted
by the norm cut. The width must cover that gap. The sentinel 256
means the whole column. Only 110 full-support inputs use shorter
strips. The counts for widths 3, 4, 5, 6 and 8 are 3, 1, 101, 3 and 2.
At nonintegral walls the graph is generated on demand without a
length strip.

Here are details of the one step where the Hecke action can yield
$F_y+F_{y'}$ with the same leading length $l$. Coefficientwise
positivity of ordinary KLV polynomials (ALTV, Definition 18.9 and
Theorem 18.10) bounds either column by this sum. For a descent of
$y$, the preceding local basis expresses an ascent coefficient by
higher descent coefficients. A nonparity coefficient there is zero.
When $j$ is real nonparity for $y$ we use

$$
 H_j F_y=\sum_z q^{(l-\ell_z+1)/2}\mu(z,y)F_z,\qquad
 \mu(z,y)=[q^{(l-\ell_z-1)/2}]P_{zy}.
$$

The sum uses descents $z$ for $j$ with $l-\ell_z$ positive and odd.
Indeed $H_j e_y=0$. In the basis $v^{-\ell_x}e_x$ the operator
$v^{-1}H_j$ has degree at most one, with degree-one part the
diagonal projection onto descents. Applied to $v^{-l}F_y$ the
result is bar invariant, with no positive powers. Its constant
terms are the stated leading coefficients. Subtracting the
corresponding normalized canonical columns leaves an invariant
vector of strictly negative degree and hence zero.

Write $R'$ for this sum and $p_a=P_{ay}$. At an ascent $a$ with
upper neighbor $b$, read row $b$ of this identity. The equations
in `separate.hpp` are

| Local string | Equation |
|---|---|
| Complex | $p_a=R'_b-qp_b$ |
| Imaginary I | $p_a+p_{a'}=R'_b-(q-1)p_b$ |
| Imaginary II | $p_a=R'_b-qp_b+p_{b'}$ |
| Compact imaginary | $(1+q)p_a=R'_a$ |

Primes on indices denote the other neighbor on the indicated level.
At row $b$ only higher, already determined levels enter the right
side. In the last equation the contribution from the current level
starts above the degree bound for $p_a$, so division from degree
zero uses only known data. A sum of two unknowns determines them
when one becomes known or when it reaches zero or the sum of
their upper bounds. Unresolved pairs abort the calculation. The
residual equations above the last level are checked again. The
last level itself is solved by the equations just given.

`Orbit` in `poly.hpp` stores repeated coefficients along complex and
type I single-equality ascents once. Following an equality always
increases the row length. A type II sum remains a sum. Thus a
representative of a retained row cannot lie below the strip.
For a skipped row strictly below its representative, the degree
bound at the representative forces the skipped leading correction
to be zero, except one level below the column top. The latter
corrections are restored explicitly. The integer polynomial pool
compares coefficients even on a hash collision.

## 3. Invariant forms and the two cuts

At fixed real character put $M=OA(-1)O^{-1}$ for the singular
character matrix with the orientation signs of ALTV, Definition
20.5. Here $O_{jj}=\mathrm i^{o_j}$. In the paper $F^\pm$ now denote
the outward and inward signature matrices. ALTV, Corollary 20.13
and Theorem 21.5, give $F^+M=F^-RMR$. Consequently the endpoint
uses $RMR$ and an intermediate incoming vector $a$ uses the
correction $(RMR-M)M^{-1}a$. The triangular solve in `forms.hpp`
stores two orientation parities, verifies the unwanted parity
vanishes and uses the integer signs $(-1)^{\lfloor o_i/2\rfloor}$.
The initial integral character has orientation zero.

Use ambient coordinates and set $\xi=\eta+\nu$ where
$2\eta=(1+\theta_x)\lambda$ includes twice the central shift
$\rho-\rho_J$. The shift has zero pairing with all Levi coroots.
Along $\eta+t\nu$ use the following possible points of ALTV,
Proposition 6.6(6). For positive real roots take the positive
integers $\langle t\nu,\alpha^\vee\rangle$ congruent to
$1+\langle\lambda+\rho_r,\alpha^\vee\rangle$ modulo two.
Here $\rho_r$ is half the sum of positive real roots. For a
positive complex root carried to a negative root use

$$
 \langle t\nu,\alpha^\vee\rangle =
 |\langle\eta,\alpha^\vee\rangle|+k,\quad k=1,2,\ldots
$$

Only $0<t<1$ contributes after the initial endpoint. Coincident
fractions are reduced and united before a solve. In `wall.hpp`
complex reflections normalize the parameter, including complex
descents at zero. At rational points form the simple roots of
the integral system again. To transport a nonsimple positive
generator to a simple one, reflect in a simple root with positive
pairing. In type $E_8$ this pairing is one. Such a root cannot
be integral, since otherwise the generator would decompose into
two positive integral roots. Transport along this nonintegral
step changes the discrete representative to
$s_i\lambda+\mathbf1_{\alpha_i\ {\rm real}}\alpha_i$.
The real-root correction comes from the change of the positive
real half sum. See
[Adams and Vogan, §10](https://doi.org/10.1007/978-3-319-23443-4_3).
Apply the integral rank-one rule and undo the transport.

For full support, `chamber` in `bands.hpp` compares **inward
limits**. Its key consists of the discrete class, the doubled
discrete differential and one count for each relevant root.
Write $\nu_\alpha=\langle\nu,\alpha^\vee\rangle$ and similarly
for $\eta$. The comparison uses the following facts from Lemma 5.1.

* For a positive real root the values counted are the positive
  integers of the prescribed parity. The discrete parameter is
  fixed, and an odd real coroot cannot have zero pairing.
* For a positive complex root with $\theta\alpha>0$, dominance
  gives $|\nu_\alpha|\le\eta_\alpha$. This remains true after
  contraction and along the joining segment.
* When $\theta\alpha<0$ for a positive complex root, dominance
  gives $\nu_\alpha\ge|\eta_\alpha|$. The candidates are
  $|\eta_\alpha|+k$ for $k=1,2,\ldots$.

`keep` counts only values **strictly below** the endpoint.
Thus even if an endpoint lies on a wall, the count selects its
inward interval. Equal counts for each root put the two slightly
contracted parameters in a convex region where all standards
are irreducible by ALTV, Proposition 6.6(1),(6).

In the compact picture fix the same positive form on a common
lowest type of multiplicity one. Lemma 5.1 proves continuity on
each isotypic component using the action on that type. The Gram
matrix stays nonsingular, so its inertia is constant along the
segment. This justifies adding the coefficients in `forms.hpp`,
including cancellation between different rays. The graded value
at a wall still requires the jump formula. For a large denominator
`center` may replace a representative by the barycenter of its open
affine face. The program checks integer parts and integrality of all
root pairings, the discrete projection and the same strict counts.

Every proper constituent of a standard at fixed character decreases
the continuous norm strictly. The graded pieces are made up of those
constituents. This proves one-way growth of the discrete norm for
both triangular matrices and every chain in their inverses. Radial
motion and the initial compact restriction preserve it. These are
the hypotheses used in ALTV, (15.1e) and the induction following
(21.6). For a signed input the bound is

$$
 \min\{\|(1+\theta_x)\lambda\|^2+D,\ 4\|\Lambda\|^2\}.
$$

For the initial restriction in `core.hpp`, write $U=(1+\theta)\xi$
with $\xi$ dominant in the Levi. At each step $U$ pairs nonnegatively
with every positive root $\alpha$ for which $\theta\alpha$ is positive.
For a complex reflection this follows by reflecting both roots. If one
of the new roots is the reflecting simple root, the new pairing is the
negative of the old nonpositive simple pairing. An inverse Cayley step
at a real simple root leaves $U$ fixed and adds only the test at this
root, where the pairing is zero. Thus the negative imaginary case in
`lowest` cannot occur, even on omitted standard rows. This argument
does not apply to the exterior-product terms of §4 below.

Only the resulting standard rows are filtered by norm. This cutoff
is **inclusive**. In 217 proper-support and 9 full-support records
the second key lies exactly on the bound. During Hecke multiplication
the independent length argument of §2 above applies.

### The relative phase

In a common closed flag $b$, put $h_b=\rho^\vee+f_b$ with the
ambient coweight and the Atlas torus factor. All roots of the
Levi are checked against the compact grading. For each final
compact key $t=(h,y,d)$, `atType` computes the highest weight
$\kappa_t$ with two descents to a closed flag and transports it
to this chamber. ALTV, Corollary 21.4, lets us multiply the
coefficient by the eigenvalue of $h_b(-1)$ on the lowest type,
up to one common sign. The implementation uses this eigenvalue
relative to the first type. It also computes

$$
 p(t)=\langle(1+\theta_y)(d+2\rho_J),\ 2\rho_J^\vee+2f_y\rangle
$$

and requires $p(t)-p(t_0)\equiv
4\langle\kappa_t-\kappa_{t_0},h_b\rangle\bmod 8$.
This is the `phase4` consistency test. The Python replay repeats
the congruence for both witness keys using the recorded weights.

## 4. Recovery of the ordinary compact multiplicity

`branch.hpp` uses Lemma 5.2. At a final pivot $z$, let $J_0$
consist of the real simple roots in $J$. A complex simple descent
would have zero pairing by dominance and $\theta_z$-invariance,
and normalization excludes such a descent. Hence
$w_{0,J_0}\theta_z$ preserves the positive system and is the
identity.

For $i\in J_0$ the finality condition makes the label of
$\lambda_J+\rho_r$ even. Both $\rho_r$ and $\rho_J$ have label
one there. Thus the label $d_i$ of $\lambda_J-\rho_J$ is even,
as required by the real-root step in `core.hpp`. Subtracting
$(1-\theta_z)\sum_{i\in J_0}(d_i/2)\omega_i$ leaves the class
unchanged and makes the labels on $J_0$ zero. Write $d$ for
this fixed representative. The replay checks the support, the
action on its simple roots, the fixed representative and dominance
at both recorded keys.

Vogan, (11.6g), puts negative roots in the nilradical. The opposite
nilradical in Theorem 16.6 therefore contributes positive roots
in the formula below. Write $F$ for the flag fiber and $S_y$ for
the noncompact imaginary roots and one member of each complex
pair in the positive radical. With $[y,d]$ a restricted standard,
the column before straightening is

$$
 \sum_{y\in F}(-1)^{\ell(z)-\ell(y)}
 \sum_{A\subseteq S_y}(-1)^{|A|}
      [y,d+\sum_{\alpha\in A}\alpha].
$$

The two choices in a complex pair differ by $(1-\theta_y)\alpha$.
The flag fiber obtained by descent from its open orbit is compared
with closure under all local moves. Keys include the component
class as well as the folded differential
$U=(1+\theta_y)(d+\rho_J)$. The pivot is its lower bound in the
simple-root cone by the longest-element property. Selecting a
factor adds $\alpha+\theta_y\alpha$ to $U$.
If the pairing with a simple coroot is negative, a surviving
term of straightening has folded weight $s_iU$ or $(U+s_iU)/2$.
At zero the folded weight does not change, and a move decreases
flag length. Thus the order by height and negative flag length
terminates at bounded height. The program checks each increment
before the corresponding cut. The identity of the folded weight
alone is never used to merge different component characters.

For a fixed target $T$ discard a term only when $T-U$ has a
negative simple-root coordinate. The central components agree.
No subsequent operation can take it back to the target. For
dominant final weights in the cone, pairing $T-U$ with $T+U$
also puts every predecessor inside the discrete norm bound.
These facts justify applying the cut to the initial ordinary
vector and during the exterior product and straightening.
The leading term of each generated column must have coefficient
one, with every other term strictly higher.

`compact.hpp` starts with the ordinary restricted irreducible
character, takes its first surviving coefficient $r_u$ and
subtracts $r_u$ times the inverse column at $u$. At equal height
only the exact key contributes. If $t$ is the first disagreement
of $a$ with $\epsilon c$, every preceding coefficient of that
difference has vanished. Hence $q_t=(a_t-\epsilon c_t)/2$ already
gives the negative multiplicity. The positive multiplicity is
$r_t-q_t$, using the elimination just described.

For the record `P 605` the standard pairs are $(1,1),(0,-2)$ and
the determinant is $-2$.
The ordinary multiplicities are both one. The signed dimensions
are $(1,0),(0,1)$. `atlas/examples.at` checks this independently
by ordinary and Hermitian branching in the rank-four Levi.
The commands in [README.md](README.md) also check all 29,842
rows by the C++ implementation. The second multiplicity space has a
negative direction in every case. In 659 cases it has a positive
direction as well.
