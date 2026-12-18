# Binary anyon counts at arbitrary field-line density

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Physics Commons PC-90271 / Partial result / 18 December 2026

## 1. Two bounds

Consider an alternating binary trilinear form $\tau$ on $V$ of
dimension $n=2m$. Use the flux formulation of [1,2]:
$$
 Q=4^m,\qquad R_x=\{y:\tau(x,y,V)=0\},\qquad
 r=\sum_{x\in V}|R_x|,\qquad \Delta=r-(5Q-4).
$$
The radical contains $x$ and has even binary dimension. Call $x\ne0$
exceptional if this dimension is at least four. Thus
$\Delta=\sum_{x\ne0}(|R_x|-4)$ charges at least 12 per exceptional point.

Choose **any** binary linear identification $V=K^m$ with
$K=\mathbb F_4$, and fix $\omega^2+\omega+1=0$ in $K$. Put
$$
 Z=\{x: Kx\subseteq R_x\},\qquad \rho=|Z|/Q,\qquad
 E=\#\{x\in Z\setminus\{0\}:x\text{ exceptional}\}.
$$
Here $(|Z|-1)/3$ counts singular lines shared with the chosen field
spread, in the terminology of [3,4]. We count *points*, not lines,
in $E$: the radical dimension need not be constant along a field line.

**Theorem 1.** For every $m\ge4$,
$$
                 E+1\ \ge\ 4\sqrt Q\,\rho^{10}.                 \tag{1}
$$
In particular $\Delta+12\ge48\sqrt Q\,\rho^{10}$. An excess of
$Q^{o(1)}$ would require $\rho\le Q^{-1/20+o(1)}$ uniformly in the
field structure.

**Theorem 2.** Let $m\ge2$ be even. If $\rho\ge1/16+\delta$ for
$0<\delta\le15/16$, put
$$
 L=\lceil\log_2(64/\delta)\rceil,\qquad k=48L,\qquad
 d=1+2k+4k^2+L.
$$
Then
$$
                    \Delta+4\ \ge\ 4^{-d}Q.                   \tag{2}
$$
Thus for $4\mid n$ tending to infinity and $r/Q\to5$, the limsup of the **maximum**
agreement is at most $1/16$.

Our earlier result [5] started at $\rho>9/32$ and included a
classification and better constants there. Here (1) has no cutoff;
(2) lowers the cutoff for a relative gap. Neither excludes a
sequence approaching 5 with small agreement, and (1) alone does
not exclude one even at constant agreement. The unrestricted liminf
in [2] remains open here.

\newpage

## 2. Cutting down the quadratic test

We use two elementary facts. First, a nonzero binary polynomial
**function** of degree at most $D$ on $\mathbb F_2^N$ has support
at least $2^{N-D}$. Reduce to a multilinear representative.
For a nonconstant function take a nonzero first difference in
some coordinate; its support on the other coordinates has size
at least $2^{N-D}$ by induction, and each such fiber gives at
least one support point. The constant case starts the induction.

Second, let $C_y$ be a linear family of alternating forms indexed
uniformly by a finite vector space, and let $a$ be their mean rank.
There is a common totally isotropic subspace of codimension at most
$2a$. We use this statement both over the binary field and over $K$.
It suffices that the indexing be additive.

Indeed choose a member $D_0$ of maximal rank $s>0$ and restrict
the entire family to its radical. For any member $C$ of restricted
rank $t$,
$$
              \operatorname{rk} C+\operatorname{rk}(C+D_0)
                           \ \ge\ 2t+s .                       \tag{3}
$$
Keep a nonsingular $t$-block of the restriction and a complement
of the radical of $D_0$. Eliminate the former block in both forms.
The remaining two matrices differ by an invertible $s$-matrix,
so their ranks sum to at least $s$. Translation by $D_0$ preserves the distribution. Hence (3) says
the mean rank drops by at least $s/2$ at codimension cost $s$. Iterate until zero.
This mean-rank version of the restriction argument is useful below;
compare Lampert [6, Lemma 2.3].

Define the binary quadratic map $f(x)(y)=\tau(x,\omega x,y)$
with values in $V^*$, so $Z=f^{-1}(0)$. Let
$$
 B_y(v,x)=(f(v+x)+f(v)+f(x))(y),\qquad
 B(v,x):y\mapsto B_y(v,x).
$$
Since $f(\omega x)=f(x)$, the alternating forms $B_y$ are invariant
under simultaneous multiplication by $\omega$, and
$B_y(x,\omega x)=f(x)(y)$. On any $K$-subspace the radical of each
restriction is therefore a $K$-subspace: $B_y(\omega v,x)=B_y(v,\bar\omega x)$,
where $\bar\omega=\omega^2$.

Set $\beta=\Pr_{v,x}[B(v,x)=0]$. For fixed $v$ the conditions
$x,x+v\in Z$ imply $B(v,x)=f(v)$. The fiber of this linear map
is empty or has the size of its kernel. Averaging gives
$\beta\ge\rho^2$.

**Compression.** There exist a binary subspace $Y$ of codimension
$b$ and a $K$-subspace $W$ of *binary* codimension $c$ with
$$
             f(W)(Y)=0,\qquad c+3b\le10\log_2(1/\rho).        \tag{4}
$$
Thus on $W$ at most $b$ binary quadratics remain. We give the
conditioning argument next.

\newpage

## 3. Conditioning and a marked line

Use the distribution in Lampert [6, Lemmas 2.1–2.2], here on
pairs $(v,y)$ with $B_y(v,-)=0$. Their density is $\beta$: for
fixed $v$ this takes the transpose of the linear map
$x\mapsto B(v,x)$ and preserves rank. Let $b_v$ denote that rank
and let $a_y=\operatorname{rk} B_y$. For the uniform distribution
on those pairs,
$$
            \mathbb E\,2^{b_v}=\mathbb E\,2^{a_y}=1/\beta .
$$
Indeed the marginal mass of $v$ is $2^{-b_v}/(Q\beta)$, and
likewise for $y$. By concavity of the logarithm there is a $v$
with $3b_v+2\mathbb E[a_y\mid v]\le5\log_2(1/\beta)$.
Conditionally $y$ is uniform on $Y=\{y:B_y(v,-)=0\}$ of codimension
$b=b_v$. Apply (3) successively to this family. All radicals
used in the restrictions are $K$-subspaces, so the final common
isotropic space $W$ is one too. Its binary codimension satisfies
$c\le2\mathbb E[a_y\mid v]$. The identity for $B_y(x,\omega x)$ and $\beta\ge\rho^2$ prove (4).

To prove (1) assume its right side exceeds one. On $W$ write the
remaining equations as $f_1,\ldots,f_b$, by testing on a complement
of $Y$. The indicator $\prod_i(1+f_i)$ is one at zero, so
$$
 |W\cap Z|\ge2^{2m-c-2b}\ge 2^{m+2-c-3b}
                   \ge4\sqrt Q\,\rho^{10}>1 .
$$
Choose $0\ne w\in W\cap Z$. This marked vector is a fresh choice;
the conditioning vector $v$ need not belong to $Z$.

Take field coordinates starting with $w$ and extending a basis
of $W$. Use ordered binary pairs $(e_i,\omega e_i)$ within each
field coordinate. Restrict $z\in W$ by
$$
                  z_1=0,\qquad B(w,z)=0
$$
to get a binary subspace $S$ of dimension at least $2m-c-2-b$:
$B(w,z)$ already annihilates $Y$. For $z\in S\cap Z$ consider
$$
                    X=z+Tw,\qquad M(T)=\tau(X,-,-).
$$
Over the rational function field $\mathbb F_2(T)$ both $X$ and
$\omega X$ are in the radical. Here $\omega$ acts by its fixed
binary matrix. Indeed $f(X)=f(z)+T B(w,z)+T^2 f(w)=0$ as a
**formal identity**. With only two binary evaluations of a
quadratic, such an identity would not follow without controlling
the leading coefficient.

\newpage

## 4. A Pfaffian coefficient with the correct value at zero

Write $C_i(z,T)$ for the Pfaffian of $M(T)$ deleting coordinate
pair $i$. These are homogeneous of degree $m-1$ in the binary
variables of $z$ and the indeterminate $T$. Our use of a kernel
to factor Pfaffians is related to the odd-dimensional argument
in [7, Theorem 3.2]. Here the second kernel vector is prescribed
only on the simultaneous zero set, and the ambient dimension is even.

For fixed $0\ne z\in S\cap Z$ choose $j$ with $z_j\ne0$.
Then, in $\mathbb F_2[T]$,
$$
                        C_1(z,T)=T^2 C_j(z,T).               \tag{5}
$$
To see this, the determinants of the projections of the ordered
pair $X,\omega X$ to coordinate pairs 1 and $j$ are $T^2$ and 1:
the latter pair is $z_j,\omega z_j$, a binary basis. Work first
over $\mathbb F_2(T)$. If the rank is smaller than $2m-2$ both
Pfaffians vanish. Otherwise both coordinate complements give bases
modulo the radical. Appending the same ordered radical basis to
each complement gives full determinants $T^2$ and 1. Their ratio
is also the change-of-basis determinant on the quotient. Pfaffians
transform by this determinant (square and use the determinant
identity in characteristic two). This proves (5), including as a
polynomial identity.

Form the polynomial on $S\times\mathbb F_2$
$$
              P(z,t)=\sum_{i=2}^{m-1} t^{i-2}[T^i]C_1(z,T).
$$
It is homogeneous of degree $m-3$. For the above nonzero $z$ it
equals $C_j(z,t)$ by (5). At either value of $t$, this is 1
exactly at binary corank two, since $X,\omega X$ still project
to a basis on pair $j$. For $z=0$ we have directly
$$
             P(0,t)=t^{m-3} C_1(0,1).
$$
At $t=1$ pair 1 now detects corank two, and $P(0,0)=0$ since
$m\ge4$. This last point matters: the binary dimension six
example of [1,3] with $\rho=1$ does not satisfy (1).

Thus on $S\times\mathbb F_2$ the function
$$
                 (1+P(z,t))\prod_{i=1}^b(1+f_i(z))
$$
is supported at zero and at exceptional points of $Z$, via the
injection $(z,t)\mapsto z+tw$. It takes value one at zero, so
$$
 E+1\ge 2^{\dim S+1-(m-3+2b)}
      \ge 2^{m+2-c-3b}\ge 4\sqrt Q\,\rho^{10}.
$$
This proves Theorem 1.

\newpage

## 5. Popular differences for the relative bound

For Theorem 2 we need more than (4). Write $\bar u=u^2$ in $K$,
coordinatewise on vectors, and let $\operatorname{Tr}$ be the
binary trace. Recall [5, §2]:
$$
 \tau(x,y,z)=\operatorname{Tr}\big[
 \sigma(x,y,z)+A(x,y;\bar z)+A(y,z;\bar x)+A(z,x;\bar y)\big].  \tag{6}
$$
Here $\sigma$ is alternating $K$-trilinear; $A$ is $K$-trilinear
and alternating in the first two variables. Indeed the coordinate
functions $x_i,\bar x_i$ give a basis over $K$ for binary linear
functions to $K$ (evaluate on $1,\omega$ in each coordinate).
Expand the alternating form in this basis. Conjugation interchanges
the terms with zero and three bars and those with one and two;
pairing these terms gives (6). Thus
$$
 F(x)(y)=A(x,y;\bar x),\qquad f(x)(y)=\operatorname{Tr}F(x)(y),
 \qquad Z=\{x:F(x)=0\},
$$
using $\omega+\bar\omega=1$ and nondegeneracy of trace.

Put $\epsilon=\delta/64$. Call $h$ popular if
$p_h=\Pr_x[x,x+h\in Z]\ge\epsilon$. The popular set $D$ contains
zero and is invariant under multiplication by $K^*$ since $Z$ is.
By averaging $p_h$, using $p_h\le\rho$, its density satisfies
$$
             |D|/Q\ge(\rho^2-\epsilon)/(\rho-\epsilon)>1/16.
$$
Indeed $\rho(\rho-1/16)\ge\delta/16>\epsilon$.
Hence its additive span $U$ is a $K$-space of codimension at most one.

For $h\in D$ the binary map
$$
                z\mapsto A(h,-;\bar z)+A(z,-;\bar h)
$$
has rank at most $L$: the fiber over $F(h)$ contains all points
counted by $p_h$. Taking the $K$-span of its image costs at most
$L$ field dimensions. Evaluating at $z,\omega z$ separates its
two terms, so the two slices at $h$ have $K$-rank at most $L$ each.

Every element of $U$ is a sum of at most 48 popular elements.
Indeed, on a shortest path of length $\ell$ from zero by steps in
$D$, the translates of $D$ centered at vertices $0,3,6,\ldots$
(indices along the path) are disjoint: intersection would give
a shortcut of length at most two. Thus $\lfloor\ell/3\rfloor+1
\le |U|/|D|<16$. By rank subadditivity and alternation, all slices
in all three slots of $A(U,U;\bar U)$ have field rank at most
$k=48L$. Here and below $\bar U$ denotes the conjugate space in
the chosen coordinates.

\newpage

## 6. Isolating one outside direction

Apply (3) over $K$ to the alternating family $A(-,-;\bar u)$ on
$U$, $u\in U$. It gives $D_0\subseteq U$ of codimension at most
$2k$ with $A(D_0,D_0;\bar U)=0$. For each vector $e$ in a basis
of a complement, require $x\in D_0$ to satisfy
$$
            A(e,x;\bar U)=0,\qquad A(e,U;\bar x)=0.
$$
These cut out a $K$-subspace $W_0$ of codimension at most $2k+4k^2$
in $U$. By expansion in the first two slots, for all $x\in W_0$
$$
              A(x,U;\bar U)=A(U,U;\bar x)=0 .               \tag{7}
$$
Consequently for all $t\in K$, $\tau(tx,-,-)$ on $U$ is just the
trace of $t\sigma(x,-,-)$. Its binary radical there for $t\ne0$
is the $K$-radical of the latter contraction, by trace duality.

If $U=V$, this radical has field dimension at least two for each
nonzero $x\in W_0$, by evenness of $m$. We obtain
$\Delta\ge12(|W_0|-1)\ge |W_0|-4\ge 4^{-d}Q-4$.

Now suppose $V=U\oplus Ka$. Write $H(y,\bar z)=A(y,a;\bar z)$
on $U$. We first show
$$
                 \Pr_{x\in U}[H(x,\bar x)=0]>1/4+\delta.     \tag{8}
$$
Let $\lambda=|Z\setminus U|/Q$. The three nonzero cosets of $U$
each have $Z$-mass $\lambda/3$, normalized by $Q$. Two independent
points of $V$ both in $Z$ but in different cosets have probability
$$
   2\lambda(\rho-\lambda)+2\lambda^2/3
              \ge 2\rho\lambda/3 .
$$
Their difference is outside $U$ so this probability is at most
$\epsilon$, by averaging $p_h$ there with ambient normalization.
Hence $\lambda\le3\epsilon/(2\rho)\le3\delta/8$. Since $H(x,\bar x)$
is $F(x)(a)$, the probability in (8) is at least $4(\rho-\lambda)$,
as claimed.

By character orthogonality in $K$, (8) implies that for some
$c_0\in K^*$ the binary quadratic $q(x)=\operatorname{Tr}(c_0 H(x,\bar x))$
has bias $\mathbb E(-1)^{q(x)}\ge4\delta/3$. The square of the
bias is at most the fraction of points in the polar radical $N$:
average $(-1)^{q(x+h)+q(x)}$ over $x,h$ and sum over $x$ first.
In fact $N$ is a $K$-space of field codimension at most $L$. Indeed
$x\in N$ precisely when, for every $z\in U$,
$$
           c_0 H(x,\bar z)=\overline{c_0 H(z,\bar x)} .       \tag{9}
$$
To see this, conjugate the second polar term under the trace and
vary $\bar z$. This also proves field linearity. The fraction
$4^{-\operatorname{codim}_K N}$ is at least $(4\delta/3)^2$.

\newpage

## 7. Three multiples and a binary Schur complement

Set $W_1=W_0\cap N$, of field codimension at most $d$ in $V$.
On it $c_0 H(x,\bar x)$ is binary by (9), a quadratic over the
binary coordinates (take a binary linear projection fixing 1).
Thus at least $|W_1|/4$ vectors have $H(x,\bar x)=0$ by the
support estimate on the zero indicator. This set is stable under
$K^*$ and lies in $Z$ by (7).

Fix such a nonzero $x$. We claim at least one of $\tau(tx,-,-)$
for $t\in K^*$ has binary corank at least four. On $U$, the
$K$-radical of $\sigma(x,-,-)$ contains $Kx$ and has odd dimension,
since $m-1$ is odd. If this dimension is at least three, the two
new binary columns can cut the old radical by at most two binary
dimensions, proving the claim. Suppose therefore it equals $Kx$.
The latter remains in the full radical for all these multiples
since $x\in Z$. Take a $K$-complement $D_1$ to $Kx$ in $U$ with
nondegenerate alternating form $S=\sigma(x,-,-)|_{D_1}$.

For $u\in K,\ z\in D_1$, expanding (6) gives
$$
 \begin{aligned}
 \tau(tx,ua,z)&=\operatorname{Tr}\big[(tP_u+\bar t Q_u)(z)\big],\\
 P_u(z)&=u\sigma(x,a,z)+\bar u A(z,x;\bar a),\\
 Q_u(z)&=uH(z,\bar x)+\bar u\,\overline{H(x,\bar z)}
      =(u+\bar u c_0/\bar c_0)H(z,\bar x).
 \end{aligned}                                                \tag{10}
$$
Here the $H(x,\bar z)$ term was conjugated inside the trace, and
the last equality uses (9). Since $u\mapsto u+\bar u c_0/\bar c_0$
kills $c_0$, $Q_1,Q_\omega$ are binary dependent.

Write $\langle\ ,\ \rangle$ for the alternating pairing induced by
$S^{-1}$ on the field dual. On eliminating $D_1$, the remaining
binary alternating form on $Ka$ has off-diagonal entry
$$
 \tau(tx,a,\omega a)+
 \operatorname{Tr}\Big(t^{-1}
 \langle tP_1+\bar t Q_1,tP_\omega+\bar t Q_\omega\rangle\Big).
                                                               \tag{11}
$$
Indeed the vector representing the cross functional with respect to
$\operatorname{Tr}(tS)$ is obtained by applying $t^{-1}S^{-1}$ to
the field functional in (10); substitution gives (11) in
characteristic two.

The only potential constant in the trace has coefficient
$\bar t^2/t=1$ and vanishes by the dependence just proved. The
other terms scale by $t$ or $\bar t$, and the direct entry is also
binary linear in $t$. Thus (11) agrees on $K^*$ with a binary
linear functional on $K$. It vanishes for at least one nonzero $t$,
giving two further radical dimensions in addition to $Kx$.

Consequently
$$
             E\ge (|W_1|/4-1)/3,\qquad
             \Delta\ge12E\ge |W_1|-4\ge 4^{-d}Q-4.
$$
This proves (2).

\newpage

## 8. Scope and checks

The two estimates use different information. The first needs few
quadratic tests on a large subspace, even if the mixed terms are
large elsewhere. The second also controls cross terms in the
contraction. Without (9), binary dependence in (10) can fail.
For example at the level of (11), take direct entry and both
$P$'s zero, with $Q_1,Q_\omega$ pairing to $\omega$. The trace
then equals one for all three nonzero scalars. This is a test of
the algebraic implication, not a counterexample to the theorem.

To see the new range is nonempty, let $U$ have positive field
dimension $m-1$ and take $V=U\oplus Ka$ with outer coordinate $s$.
Use $A(x,y;\bar z)=s(x)H(y_U,\bar z_U)+s(y)H(x_U,\bar z_U)$ in
(6) with $H$ the identity matrix. For $s(x)=0$, membership in $Z$
means an even number of nonzero entries in $x_U$. For $s(x)\ne0$
it means $x_U=0$. Hence
$$
           \rho=\frac{4^{m-1}+(-2)^{m-1}+6}{2\cdot4^m}
                   \longrightarrow 1/8 .
$$
This family is covered eventually by both theorems along even $m$ but not by
the hypothesis of [5]. No optimality of either exponent or cutoff
is asserted.

## References

1. C. Shen, [Maximal Total Quantum Dimension at Bounded Rank in Dijkgraaf-Witten Theories](https://arxiv.org/pdf/2609.26914v1), Propositions 3.5–3.6 and 3.10.
2. X. Zhang and Z. Cui, [Physics Commons PC-90271, proposal #2651](https://github.com/OpenRSI-Foundation/physics-commons/issues/2651), [previous general bounds and constructions](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/584f4a85bf519be66e0529f5f910c8c052480f02/fluxgap).
3. J. Draisma and R. Shaw, [Some noteworthy alternating trilinear forms](https://arxiv.org/pdf/1102.4768v1), §3.
4. I. Cardinali, L. Giuzzi and A. Pasini, [A geometric approach to alternating k-linear forms](https://arxiv.org/pdf/1601.08115v1), Problem 2.2 and Theorems 1.6–1.7.
5. X. Zhang and Z. Cui, [A gap for binary fluxes sharing field lines, #2763](https://github.com/OpenRSI-Foundation/physics-commons/issues/2763), [proof, especially §2](https://github.com/DelicateNorman/pc-90271/blob/0ea7d90aa4de7d05fe974430d3a5d91715eb2265/submission/proof.md).
6. A. Lampert, [Slice Rank and Analytic Rank for Trilinear Forms](https://arxiv.org/pdf/2404.19704v2), Discrete Analysis 2025:25, Lemmas 2.1–2.3.
7. J. Draisma and R. Shaw, [Singular lines of trilinear forms](https://arxiv.org/pdf/0909.5676v1), Theorem 3.2.
