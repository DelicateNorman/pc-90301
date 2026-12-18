# Random inputs and local entanglement annihilation

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90301 / Partial solution / 18 December 2026

## 1. Results

Write $\mathcal N:M_a\to M_b$ for a quantum channel. It is
$n$-LEA if $\mathcal N^{\otimes n}$ sends every state to a fully
separable state of the $n$ output systems. Is being $n$-LEA for
all $n$ equivalent to being entanglement breaking (EB) [1–3]?
Here we prove a necessary norm bound, resolve two classes and
give a reduction of the remaining general problem.

Use the normalized Choi state
$\rho=a^{-1}\sum_{ij}E_{ij}\otimes\mathcal N(E_{ij})$.
All tensor norms below use the **real** spaces of Hermitian
matrices. Let
$$
 \gamma(Z)=\inf_{Z=\sum_j X_j\otimes Y_j}
                      \sum_j\|X_j\|_2\|Y_j\|_1
$$
with Hilbert–Schmidt norm on the input side and trace norm on the
output side. Write $r(Z)$ for the analogous norm using two
Hilbert–Schmidt norms, the usual realignment norm [4].
Then $r\le\gamma$, and both are at most one for separable states.

**Theorem 1.** If $\mathcal N$ is $n$-LEA, then
$$
 \gamma(\rho)^n\le
 4\sqrt{1+a^{-n}}\left(\frac94+\ln2+2bn\ln(1+8n)\right).     \tag{1}
$$
In particular all-powers LEA implies $\gamma(\rho)\le1$.
If $\gamma(\rho)>1$, a Haar random pure input has probability
at most exponentially small in $n$ of giving a fully separable
output. If $r(\rho)>1$, then for every
$0<\xi<\ln r(\rho)/\ln b$, the output has entanglement depth
greater than $\xi n$ except with exponentially small probability.

**Applications.**

- For Choi states supported on the symmetric subspace in any
  dimension, all-powers LEA is equivalent to EB. We give a
  finite-power stability estimate. An explicit five-dimensional
  PPT example passes realignment but fails 20000-LEA.
- For the real cyclic sign-invariant two-qutrit family in §6,
  restricted to PPT Choi states, all-powers LEA, EB and passing
  realignment are equivalent. One example is 2-EB, fails
  64-LEA, and typically gives depth above $n/8$ despite positive
  partial transpose across every cut.

Section 9 reduces possible counterexamples to a one-parameter
Werner family. We do **not** settle that interval or the full
implication in [1].

\newpage

## 2. Dual tests and a Gaussian identity

The hypotheses here concern ordinary quantum inputs, not all
block-positive inputs. The latter hypothesis appears in cone
resilience [5]; compare especially its twirling method in §3.2
and Lorentz-cone test in §5. We will use only pure quantum inputs
in deriving (1). The known qubit and 2-EB obstructions [3] use
tensor-stable positivity [2]. Our main estimate does not assume
a classification of such maps.

We record the norm duality explicitly. The unit ball of $\gamma$
is the convex hull of $X\otimes\sigma$ for Hermitian $X$ of
Hilbert–Schmidt norm one and pure states $\sigma$: spectrally
decompose the second factor and absorb signs in the first.
This convex hull is compact and the infimum is attained. Thus
by finite-dimensional duality,
$$
 \gamma(\rho)=\max_L \frac1a
                   |\operatorname{Tr}_{\rm sup}(L\mathcal N)|,
 \qquad
          \sup_{\sigma\text{ pure}}\|L(\sigma)\|_2\le1 .       \tag{2}
$$
Here $L:M_b\to M_a$ is Hermiticity preserving, extended complex
linearly; the superoperator trace is the trace as a linear
endomorphism of the matrix space. Indeed in an orthonormal
Hermitian basis $H_j$,
$\rho=a^{-1}\sum_j H_j^{\mathsf T}\otimes\mathcal N(H_j)$.
Pair with the functional $X\otimes Y\mapsto
\operatorname{Tr}(X^{\mathsf T} L(Y))$. Transposition preserves
the Hilbert–Schmidt norm, giving (2). Restricting to
$\|L\|_{2\to2}\le1$ gives $r(\rho)$ instead: it is the sum
of singular values of the coefficient matrix in orthonormal
bases. Changing to matrix units uses unitary basis changes
over the complex numbers and gives the realignment formula.

Fix $L$ with positive normalized trace $\mu$ in (2). Put
$D=a^n$, take a standard complex Gaussian vector $g$ of length
$D$ (independent coordinates of variance one), and set
$$
 X=gg^*,\quad Y=\mathcal N^{\otimes n}(X),\quad
             f(g)=\operatorname{Tr}[(X-I)L^{\otimes n}(Y)] .
$$

For Hermitian $H,K$,
$\mathbb E[\operatorname{Tr}((X-I)H)\operatorname{Tr}(XK)]
=\operatorname{Tr}(HK)$ by the two Gaussian pairings. Expanding
in a Hermitian basis and using multiplicativity of the trace,
$$
    \mathbb E f(g)=(a\mu)^n,\qquad
    \mathbb E(\operatorname{Tr}Y)^2=D(D+1).                  \tag{3}
$$
The second identity uses trace preservation and the mean and
variance of $\|g\|^2$, both $D$. The normalized input
$X/\operatorname{Tr}X$ is Haar pure.

\newpage

## 3. Uniform estimate on product directions

Call a state $k$-producible if it is a convex combination of
products of pure states on blocks of at most $k$ sites, allowing
different partitions in the combination. Entanglement depth is
the least such $k$. Full separability means $k=1$.

Use either $k=1$ with the full class (2), or arbitrary
$1\le k\le n$ with $\|L\|_{2\to2}\le1$. For each allowed pure
block product $\sigma$,
$$
                       \|L^{\otimes n}(\sigma)\|_2\le1 .
$$
For $k=1$ this is multiplicativity on products. In the second
case Hilbert-space operator norms multiply on tensor powers.
This distinction is essential: we do not tensor the
state-to-Hilbert–Schmidt bound on entangled inputs.

Define $Z_k$ as the supremum over these products of
$|\operatorname{Tr}[(X-I)L^{\otimes n}(\sigma)]|$.
For a fixed Hermitian $B$ of Hilbert–Schmidt norm at most one,
$W=\operatorname{Tr}((X-I)B)$ has the law of
$\sum_j\lambda_j(E_j-1)$ with eigenvalues $\lambda_j$ and
independent mean-one exponentials $E_j$. Therefore
$$
             \ln\mathbb E\exp(\pm W/2)\le 1/4,
$$
since $-\ln(1-u)-u\le u^2$ for $|u|\le1/2$ and
$\sum_j\lambda_j^2\le1$.

For each block take a Euclidean $1/(4n)$-net of unit vectors of
cardinality at most $(1+8n)^{2 b^k}$ by disjoint ball packing.
The corresponding pure projectors approximate in trace norm
within $1/(2n)$ by expanding the difference of outer products.
Replacing one block at a time changes the functional by at most
$Z_k/(2n)$ per block: use the spectral decomposition of the
difference with all other blocks fixed. Thus $Z_k$ is at most
twice the maximum on the nets. There is one partition for
$k=1$ and at most $n^n$ in general, by assigning block labels.
With
$$
 h_k=\tfrac14+\ln2+2n b^k\ln(1+8n)
                    +\mathbf1_{\{k>1\}}n\ln n,
$$
a union bound and the preceding exponential moments yield
$$
 \Pr[Z_k>4(h_k+t)]\le e^{-t}\quad(t\ge0),\qquad
 \big(\mathbb E Z_k^2\big)^{1/2}\le4(h_k+2).                  \tag{4}
$$
For the latter, dominate by $4(h_k+E_1)$ in distribution.

\newpage

## 4. Proof of Theorem 1

If $Y/\operatorname{Tr}Y$ is $k$-producible, convexity implies
$$
                           |f(g)|\le Z_k\operatorname{Tr}Y.   \tag{5}
$$
If $\mathcal N$ is $n$-LEA take $k=1$, maximize in (2) and
use (3)–(5) and Cauchy–Schwarz. This gives
$(a\gamma(\rho))^n\le4(h_1+2)\sqrt{D(D+1)}$, proving (1).
The right side of (1) grows only as $O_b(n\ln n)$, giving the
all-powers claim.

**Local processing.** In particular, for any fixed block of $j$
copies of an all-powers LEA channel, any nonzero CP map obtained
by completely positive preprocessing and postprocessing on the
block has normalized Choi norm $\gamma\le1$. Indeed group the
$jn$ outputs into $n$ blocks and use preservation of separability
under local processing. We do not need trace preservation: for
the resulting map $T$ replace $a$ in the normalized superoperator
trace by $m=\operatorname{Tr}T(I)>0$. The left hand mean in
(3) becomes $(m\mu)^n$. Also
$\operatorname{Tr}Y=g^*(T^*(I))^{\otimes n}g$ has second moment
$m^{2n}+(\operatorname{Tr}[(T^*(I))^2])^n\le 2m^{2n}$.
Thus the same limit applies to normalizing the Choi matrix by
its trace.

**Typical inputs.** For $k=1$ take $\mu=\gamma(\rho)>1$.
For the depth assertion take $\mu=r(\rho)>1$ and
$k=\lfloor\xi n\rfloor$ for all large $n$ (one may cap $k$ at
$n$; in fact $r(\rho)\le b$ by the Schmidt decomposition for
pure states and convexity). Choose $\delta>0$ small enough
that $e^\delta<\mu$ or, respectively, $e^\delta b^\xi<\mu$.
Outside an event of probability at most $e^{-n}+e^{-\delta n}$,
(4) and Markov's inequality give
$$
      Z_k\le4(h_k+n),\qquad \operatorname{Tr}Y\le De^{\delta n}.
$$
Their product is at most $(a\mu)^n e^{-c n}$ for some $c>0$
and all large $n$. But $f$ is a real polynomial of degree at
most four in independent real Gaussian coordinates. By
Carbery–Wright [6, Theorem 8, degree and parameter both four],
$$
 \Pr\{|f|\le(a\mu)^n e^{-cn}\}\le C e^{-cn/4},
$$
since $\mathbb E|f|\ge(a\mu)^n$. This proves both claims by
(5). The conclusion concerns the Haar pure input, since the
normalized output is independent of the Gaussian radius.

\newpage

## 5. Choi states supported on the symmetric subspace

Suppose $a=b=d$ and let $F$ swap the two systems. There is a
stability estimate for **any** Choi state, with $t=\gamma(\rho)$:
$$
 \inf_{\omega\in\mathcal S_{\rm sym}}\|\rho-\omega\|_1
                  \le \sqrt{d\,(t^2+1-2\operatorname{Tr}(F\rho))},
                                                               \tag{6}
$$
where $\mathcal S_{\rm sym}$ is the convex hull of the identical
pure products $\sigma\otimes\sigma$. Indeed §2 gives a decomposition
$\rho=\sum_i p_i t X_i\otimes\sigma_i$ with probabilities $p_i$,
$\|X_i\|_2=1$ and pure states $\sigma_i$. Compare to
$\omega=\sum_i p_i\sigma_i\otimes\sigma_i$. Then
$$
 \begin{aligned}
 \|\rho-\omega\|_1^2
     &\le d\sum_i p_i\|tX_i-\sigma_i\|_2^2\\
     &= d\big(t^2+1-2\operatorname{Tr}(F\rho)\big),
 \end{aligned}
$$
using $\operatorname{Tr}(F(X\otimes Y))=\operatorname{Tr}(XY)$.

**Theorem 2.** If $\rho$ is supported on the symmetric subspace,
then all-powers LEA is equivalent to EB. For an $n$-LEA map
of this form the trace norm distance in (6) is at most
$\sqrt{d(K_n^{2/n}-1)}$, with $K_n$ the right hand side of (1).

Indeed $\operatorname{Tr}(F\rho)=1$, so (6) and Theorem 1 give
the distance estimate and the limiting conclusion. Here and
below we use Choi separability equivalently to EB: a separable
decomposition reads as a measure-and-prepare representation by
transposing and scaling the first factors. Such a representation
immediately gives all-powers LEA.

This applies, for instance, to all mixtures of symmetric Dicke
projectors with maximally mixed input marginal, including the
cyclic family in [7, §V]. In that setting the usual realignment
test cannot exclude PPT entangled examples [7, Remark V.5].
Section 8 supplies an explicit strict $\gamma$ test with a
finite-copy guarantee. By §4 the same support argument also
applies after local filtering and normalization, provided the
two filtered systems have equal dimensions.

\newpage

## 6. Real cyclic sign-invariant qutrits

Consider the real two-qutrit family invariant under simultaneous
cyclic shifts and simultaneous diagonal signs [7, §IV].
Write its unnormalized matrix as
$$
 \begin{aligned}
 R(D,B,C,p,q)={}&\sum_{i=0}^2\big(
 D|ii\rangle\langle ii|+
 B|i,i+1\rangle\langle i,i+1|+
 C|i+1,i\rangle\langle i+1,i|\big)\\
 &+\sum_{i\ne j}\big(p|ii\rangle\langle jj|+
                            q|ij\rangle\langle ji|\big).
 \end{aligned}                                                \tag{7}
$$
Indices are cyclic and entries real. Indeed sign invariance
requires an even number of each index in a nonzero entry;
cyclic symmetry and Hermiticity give (7). Put $s=D+B+C>0$.
Both marginals are $sI$; the Choi state is $\rho=R/(3s)$.
Partial transposition interchanges $p,q$. Positivity and PPT
together are equivalent to
$$
 B,C\ge0,\qquad D\ge\max(p,-2p,q,-2q),\qquad
             BC\ge m^2,\quad m=\max(|p|,|q|),                \tag{8}
$$
by the three-dimensional diagonal block and three two-dimensional
blocks. Here PPT means positive under partial transposition.

**Theorem 3.** Under (8) the following are equivalent:

1. The channel with Choi state $\rho$ is all-powers LEA.
2. The channel is EB.
3. $|D+\zeta B+\zeta^2 C|\le s-3m$, where $\zeta=e^{2\pi\mathrm i/3}$.

Indeed the last test is $r(\rho)\le1$. Realignment of $R$ gives
one circulant block with first row $(D,B,C)$ and three blocks
$\left(\begin{smallmatrix}p&q\\q&p\end{smallmatrix}\right)$,
up to permutations. Hence
$$
                  r(\rho)=\frac{s+2|D+\zeta B+\zeta^2 C|+6m}{3s}.
                                                               \tag{9}
$$
Compare [8, Eqs. (13)–(14)] on a slice and [7, Theorem VI.5
and Remark VI.8] on the extremal-coherence construction. By
Theorem 1 it remains to prove separability under test 3.

**Product building blocks.** We work in the unnormalized separable
cone. First, $R(2,t,t^{-1},p,q)$ is separable for $t>0$ and
$|p|,|q|\le1$. On sites $0,1$ take the product of vectors
$(\sqrt t,e^{\mathrm i\alpha},0)$ and
$(1/\sqrt t,e^{\mathrm i\beta},0)$. Average its projector over
simultaneous diagonal signs and **sum** the three cyclic shifts.
The two coherences are controlled by $\alpha+\beta$ and
$\alpha-\beta$ respectively. Taking these independently zero
or $\pi$ gives all four sign corners, then use convexity.

\newpage

**Flat block.** Also $R(1,1,1,1,q)$ is separable for
$-1/2\le q\le1$. Use $(e^{\mathrm i\theta_j})_{j=0}^2$ and
its conjugate. Average the product projector over simultaneous
signs. Zero phases give $q=1$; taking
$e^{2\mathrm i\theta_j}=\zeta^j$ and averaging also with its
conjugate gives $q=-1/2$. Interpolate. Extra nonnegative
diagonal coefficients can always be supplied by product projectors.

**Completion.** For $m=0$ the claim is immediate. Otherwise
divide all five parameters by $m$, retaining their names, so
$m=1$. Then $D\ge1$ and $BC\ge1$. If $D\ge2$ use the first
block with $1/C\le t\le B$ and add diagonal terms. For $D<2$,
at least one of $p,q$ equals $+1$ by (8). By partial transposition,
which preserves the separable cone, assume $p=1$.

Set $w=D-1\in[0,1)$. Since $s\ge3$, squaring test 3 gives
exactly
$$
                 w(B+C-2)+(B-1)(C-1)\ge0 .                  \tag{10}
$$
We claim we can mix weight $1-w$ of the flat block with weight
$w$ of the first block, without exceeding either $B$ or $C$.
If $B,C\ge1$ take $t=1$. Otherwise exchange $B,C$ if necessary
by reversing the cyclic indices, so $B<1<C$. In this case
$B+C>2$ and (10) gives
$$
 w\ge\frac{(1-B)(C-1)}{B+C-2}>1-B .
$$
Set $t=1-(1-B)/w$. Then $t>0$, $1-w+wt=B$ and
$1-w+w/t\le C$ by this same inequality.

The mixture has diagonal parameter $1+w=D$ and coherence $p=1$.
The range of possible $q$ is
$$
            (1-w)[-1/2,1]+w[-1,1]=[-D/2,1],
$$
which covers (8). This proves Theorem 3, including the case
$w=0$ where only the flat block is used. The PPT hypothesis
is essential to the scope of this argument.

**Relation to previous classifications.** In [8] the shifted
basis has $D=p$ and an additional swap coherence; in [7] the
extremality assumption in Theorem VI.5 is singled out in
Remark VI.8. The interpolation with two-site blocks above does
not require extremality. Neither the cyclic decomposition nor
the use of the realignment norm as a separability test is being
assumed to imply a local annihilation theorem; that implication
in the needed direction is (1).

\newpage

## 7. A PPT example with linear entanglement depth

Take $(D,B,C,p,q)=(2,4,1,2,0)$ in (7), the endpoint
$\alpha=4$ of the bound-entangled range in Horodecki et al.
[9, Eqs. (2)–(5)]. It satisfies (8), and (9) gives
$$
                r(\rho)=(19+2\sqrt7)/21>289/250 .
$$
This channel is 2-EB: with an untouched qubit the output is PPT
because transposition after the channel is CP, and PPT implies
separability on $2\times3$ by [10, Theorem 3]. This example
therefore survives the necessary 2-EB test from [3, Theorem III.5].
Here 2-EB is a reference-system statement, distinct from 2-LEA.

For $n=64$ the right side of (1) is less than
$$
         4(1.01)(3+384\cdot25/4)<10000<(289/250)^{64},
$$
using $\ln513<25/4$ and $\ln2<3/4$. Hence the channel is not
64-LEA. Moreover $(289/250)^8>3$, so Theorem 1 applies to
$\xi=1/8$. Except with exponentially small probability, a Haar
pure input gives entanglement depth above $n/8$. Nevertheless
**every** output is PPT across **every** cut, since partial
transposition just replaces the corresponding local channels
by other CP maps. The depth conclusion thus cannot be obtained
by finding a negative partial transpose.

## 8. A strict test beyond realignment

Use five cyclic indices. With unnormalized vectors
$v_i=|i,i+1\rangle+|i+1,i\rangle$, put
$$
      \rho=\frac1{55}\sum_{i=0}^4
                  (5|ii\rangle\langle ii|+3v_i v_i^*).
$$
Both marginals are $I/5$. The state has symmetric support.
In its partial transpose the block on the $|ii\rangle$ is
$(5I+3A)/55$ with $A$ the adjacency matrix of the five-cycle,
and the rest is diagonal nonnegative. The minimum eigenvalue
of $A$ is $-(1+\sqrt5)/2$ by Fourier diagonalization, proving
PPT. Realignment has this same diagonal-sector block, and on
the ten oriented edges it is $3/55$ times a permutation,
zero on the remaining labels. Thus $r(\rho)=(25+30)/55=1$.

We obtain an explicit quantitative test by perturbing the swap
functional in (6). Let $H=\mathbf1\mathbf1^{\mathsf T}-2A$,
the Horn matrix of [7, Eq. (11)]. For any probability vector
$x$, $x^{\mathsf T} H x\ge0$: the maximum of
$\sum_i x_i x_{i+1}$ occurs on a clique, since one can merge
two nonadjacent positive coordinates onto one of them without
decreasing the objective (it is affine on that segment).
Every clique has size at most two, giving the bound $1/4$.

\newpage

For a state $\sigma$ with diagonal vector $x$, put
$P_\epsilon(\sigma)=\sigma-\epsilon\operatorname{diag}(Hx)$,
$\epsilon>0$, extending linearly. Then
$$
 \|P_\epsilon(\sigma)\|_2^2
  =\|\sigma\|_2^2-2\epsilon x^{\mathsf T}Hx+\epsilon^2\|Hx\|^2
              \le1+5\epsilon^2 ,
$$
since every entry of $Hx$ has modulus at most one. Pairing
$X\otimes Y\mapsto\operatorname{Tr}(XP_\epsilon(Y))$ with
$\rho$ gives $1+\epsilon/11$: the swap contributes one and
the diagonal expectation of the Horn matrix is
$(25-30)/55=-1/11$. Taking $\epsilon=1/55$ proves
$$
           \gamma(\rho)\ge
            \frac{1+\epsilon/11}{\sqrt{1+5\epsilon^2}}
                         =\sqrt{606/605}.
$$
This is (2) with transposition included in $L$.
At $n=20000$, using $\ln160001<12$, the right side of (1)
is less than
$$
       4(1.01)(3+200000\cdot12)<10^7<(606/605)^{10000}.
$$
Thus 20000 copies suffice to violate full separability, and
Theorem 1 gives exponentially small probability of full
separability for large $n$. We do not infer the linear depth
conclusion from this strict $\gamma$ bound. Neither finite
copy count is asserted minimal.

## 9. What remains: reduction to Werner channels

We give the reduction to specify the gap in the criteria. It
combines positive postprocessing as in [2, Theorem 5] with
twirling as in [5, §3.2], here for ordinary PSD inputs.

If an all-powers LEA non-EB channel with input dimension $a$
exists, then one exists in the family
$$
 W_c(X)=(1+c)\operatorname{Tr}(X)I/a-cX^{\mathsf T},
   \qquad \frac1{a^2-1}<c\le\frac1{2a-1}.                   \tag{11}
$$
Conversely, any all-powers LEA example in (11) would be a
counterexample. The interval is empty for $a=2$.

Indeed by separation of the nonseparable Choi state there is
a positive map $S:M_b\to M_a$ with
$\operatorname{Tr}_{\rm sup}(S\mathcal N)<0$. To see the
convention, write the separating functional as
$X\otimes Y\mapsto\operatorname{Tr}(X^{\mathsf T}S(Y))$
as in §2. Nonnegativity on positive products says precisely that
$S$ is positive. The postprocessed map $R=S\mathcal N$ still
maps all tensor powers of input states to unnormalized fully
separable outputs.

\newpage

Average $\operatorname{Ad}_{U^*}R\operatorname{Ad}_U$ over
unitaries on the input. The averaged map retains the last property:
each tensor factor can use a different unitary, applied before
$\mathcal N$ and after $S$, and we average independently.
Its superoperator trace remains negative. By unitary covariance
it has form $\alpha X+\beta\operatorname{Tr}(X)I$: on a rank-one
projector it must be scalar on its line and on its orthogonal
complement, with the same two constants throughout the orbit.

Normalize to trace preservation by dividing by the positive
scalar $\alpha+a\beta$ (a nonzero positive map of this form
cannot have zero output trace on all states). The normalized
map is $X\mapsto (1+c)\operatorname{Tr}(X)I/a-cX$.
Its superoperator trace is $1-(a^2-1)c<0$. Positivity on
rank-one projectors gives $c\le1/(a-1)$. Postcompose with
transposition. This preserves the required product-output
property and now gives a channel: its unnormalized Choi matrix
$(1+c)I/a-cF$ is positive.

Its partial transpose is $(1+c)I/a-c|\Omega\rangle\langle\Omega|$
for $\Omega=\sum_i |ii\rangle$, which has a negative expectation
on $\Omega$ throughout (11) and indeed for every $c>1/(a^2-1)$.
Hence the channel is not EB. If it is all-powers LEA, [3,
Theorem III.5] requires 2-EB. Testing the first two terms of
$\Omega$ therefore requires $(1+c)/a-2c\ge0$, giving (11).

**Boundary of the unprocessed test.** In fact
$$
 \gamma(\rho_{W_c})^2=\frac1a+
            \left(1-\frac1a\right)c^2(a+1)^2\le1
$$
on (11). To see this put
$P(Y)=\operatorname{Tr}(Y)I/a-c(a+1)(Y-\operatorname{Tr}(Y)I/a)$.
For a Haar pure state $\sigma$, the identity
$\mathbb E(\sigma\otimes\sigma)=(I+F)/(a(a+1))$
follows by dividing the Gaussian fourth moment by
$\mathbb E\|g\|^4=a(a+1)$. Thus
$$
 \rho_{W_c}=(1+c)I/a^2-cF/a
          =\mathbb E\big[P(\sigma)\otimes\sigma\big].
$$
For every pure $\sigma$, $\|P(\sigma)\|_2$ is the same number
$u$, the square root in the formula above. The decomposition
gives $\gamma\le u$, and the functional
$X\otimes Y\mapsto\operatorname{Tr}(XP(Y))/u$ is admissible
and attains $u$. The inequality uses $a+1\le2a-1$.
So the single Choi test cannot by itself finish the reduction.
This does not decide the tests after processing in §4.

\newpage

## References


1. Q. Qian, [Physics Commons PC-90301, proposal #2888](https://github.com/OpenRSI-Foundation/physics-commons/issues/2888) and [calibration script](https://github.com/QingyunQian/OpenProblemHunter/blob/557423a80cca2b86f4279f4dc23a2f07e9f89365/proposals/all-powers-entanglement-annihilation/verify.py).

2. A. Müller-Hermes, D. Reeb and M. M. Wolf, [Positivity of Linear Maps under Tensor Powers](https://arxiv.org/pdf/1502.05630v2), Theorem 5.

3. M. Christandl, A. Müller-Hermes and M. M. Wolf, [When Do Composed Maps Become Entanglement Breaking?](https://arxiv.org/pdf/1807.01266v2), §III.E, Lemma III.2 and Theorem III.5.

4. K. Chen and L.-A. Wu, [A matrix realignment method for recognizing entanglement](https://arxiv.org/pdf/quant-ph/0205017v5), §2.

5. G. Aubrun and A. Müller-Hermes, [Annihilating Entanglement Between Cones](https://arxiv.org/pdf/2110.11825v2), §§3.2 and 5.

6. A. Carbery and J. Wright, [Distributional and $L^q$ norm inequalities for polynomials over convex bodies in $\mathbb R^n$](https://www.intlpress.com/site/pub/files/_fulltext/journals/mrl/2001/0008/0003/MRL-2001-0008-0003-a001.pdf), Math. Res. Lett. **8** (2001), 233–248, Theorem 8.

7. A. Gulati, I. Nechita and S. Singh, [Entanglement in cyclic sign invariant quantum states](https://arxiv.org/pdf/2501.04786v2), §§IV–VI, Eq. (11), Remarks V.5 and VI.8.

8. W. Zhang, M. Ali and H. Ma, [Time-invariant negativity and persistent bound entanglement in a cyclic two-qutrit family](https://arxiv.org/pdf/2611.04568v1), Eqs. (13)–(14).

9. P. Horodecki, M. Horodecki and R. Horodecki, [Bound entanglement can be activated](https://arxiv.org/pdf/quant-ph/9806058v1), Eqs. (2)–(5).

10. M. Horodecki, P. Horodecki and R. Horodecki, [Separability of mixed states: necessary and sufficient conditions](https://arxiv.org/pdf/quant-ph/9605038v2), Theorem 3.
