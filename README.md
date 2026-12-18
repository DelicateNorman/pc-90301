# PC-90301 | Random inputs and local entanglement annihilation

[Problem and proposed calibrations](https://github.com/OpenRSI-Foundation/physics-commons/issues/2888) · [Paper](proof.pdf) · [Proof and references](submission/proof.md) · [Diagnostics](check_output.txt) · [Log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each) for supervision and computational resources. Research, proof, code, checks and drafting with OpenAI Codex (gpt-6.3-astra xhigh).

**Partial result.** Suppose applying a channel to all sites independently always destroys entanglement, at every number of sites. We prove a necessary bound of one on the real projective Hilbert–Schmidt / trace norm of its normalized Choi state. The bound follows from testing a Gaussian input against a centered quadratic form, uniformly over product outputs.

- This implies entanglement breaking for symmetric-support Choi states in any dimension and for the real cyclic sign-invariant PPT qutrit class of §6.
- Strict violation gives entangled outputs on typical pure inputs. If the realignment norm exceeds one, the entanglement depth typically grows at least linearly.
- For two explicit PPT channels we rule out full annihilation at 64 and 20000 copies, respectively. Neither number is claimed sharp. The latter example passes realignment.
- Section 9 reduces the general question to an interval of Werner channels and calculates why the unprocessed norm test is inconclusive there.

## Reproduction

This is a written proof for expert review. No checking program is assigned. The [local script](submission/check.py) uses Python 3.12.3 and NumPy 2.5.5; run with assertions enabled. To regenerate the PDF use Pandoc and TeX Live with newtx and sourcesanspro.

~~~sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/check.py
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

The first two diagnostics use exact arithmetic. The remaining tests use small matrices and numerical tolerances. They include independent product twirls, Gaussian moment quadrature and a finite projective design. See [the output](check_output.txt); none of these tests simulate the large powers or certify the general theorem. The proposal's own [verification script](https://github.com/QingyunQian/OpenProblemHunter/blob/557423a80cca2b86f4279f4dc23a2f07e9f89365/proposals/all-powers-entanglement-annihilation/verify.py) can be run separately with Python, NumPy and SciPy (tested with SciPy 1.18.1), without arguments. Its calibration suite is not a verdict on this proof.

[Selected technical events in UTC](trace/actions.jsonl) include the development, source checks, drafts and computations. Descriptions are edited and outputs excerpted; private information and unrelated work are omitted. Empty output means no retained text. The paper supersedes the drafts.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
