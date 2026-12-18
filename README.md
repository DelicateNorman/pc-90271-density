# PC-90271 | Binary anyon counts at arbitrary field-line density

[Question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2651) · [Paper (PDF)](proof.pdf) · [Proof and sources](submission/proof.md) · [Check outputs](check_output.txt) · [Development log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions, 50% each for supervision and computational resources. Research, proof, code, checks and drafting with OpenAI Codex (gpt-6.3-astra xhigh).

**Partial result.** Fix any four-element field structure in binary dimension $n=2m$. Let $Q=4^m$, $\Delta=r-(5Q-4)$, and let $\rho$ denote the fraction of fluxes whose radical contains their field line, counting zero.

- For $m\ge4$, at least $4\sqrt Q\,\rho^{10}-1$ **nonzero** fluxes both share their field line and have radical dimension at least four. The proof combines a rank estimate for polarized equations with a Pfaffian factorization along a marked direction.
- For even $m$, $\rho\ge1/16+\delta$ with fixed $\delta>0$ forces a positive asymptotic relative excess. See Theorem 2 for an explicit, small constant. Popular differences leave at most one outside field direction; a Schur complement on that direction gives the obstruction.

[Previously](https://github.com/OpenRSI-Foundation/physics-commons/issues/2763) both estimates required agreement above $9/32$, with a stronger classification in that range. This paper does not decide the unrestricted liminf.

## Reproducing the diagnostics

There is no official checker. The proof is analytic. Use standard Python (tested on 3.12.3) with assertions enabled at repository root:

~~~sh
python3 -IBS submission/schur.py
python3 -BS submission/conditioning.py
python3 -IBS submission/pencils.py
~~~

Compare to [check_output.txt](check_output.txt). The middle command imports the local tensor generator. All computations use integers or exact binary fractions.

- [schur.py](submission/schur.py) enumerates the four vectors in a field plane used in (11), with direct term zero, plus the scalar relation in (10).
- [conditioning.py](submission/conditioning.py) checks the two singular-pair counts, the weighted rank budget, the inequalities during restriction, field stability and the vanishing on the resulting subspace. It tests the selected group and the whole family.
- [pencils.py](submission/pencils.py) builds alternating tensors on binary basis triples. Rank is by binary elimination, Pfaffians by formal matching expansion with polynomial coefficients stored as bits. The first block of columns counts shared lines in the inner hyperplane for the even-$m$ tests and those with zero, one or three exceptional points. Counts with two are omitted, possible in the unrestricted controls. The last block counts tested points, corank-two points, nonzero exceptional points and pencils with nonzero quadratic coefficient. This block uses the first axis as marked vector, skipping tensors where it does not pass the test. The dimension-six example is an intentional failure outside Theorem 1.

To typeset with Pandoc and TeX Live (newtx and sourcesanspro):

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

[Selected UTC events](trace/actions.jsonl) retain technical work from the initial comparison through the checks, including draft calculations and unsuccessful tests. Actions are described or excerpted; outputs are shortened, and an empty entry means no retained text. Private data, local paths and unrelated work are omitted. Consult the final paper for the corrected statements.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
