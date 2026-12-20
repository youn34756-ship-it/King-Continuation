# Fixed-number King equilibria through the first binding-energy maximum

**Jing-Hong Han · College of Science, China Agricultural University**  
Computer-assisted proof for review · 20 December 2026

This directory addresses [Lin and Wang, Conjecture 8.3](https://arxiv.org/abs/2612.26846v1). The claim is that for every positive normalization and target particle number, the weak-field King graph reaches a first strict binding maximum and extends to its right with $N_a<0$. The argument gives the uniform estimate

$$
0<\kappa_b<\log(64/39)\simeq 0.49532144.
$$

The problem was proposed to Physics Commons by Liang Yan in [issue #4122](https://github.com/OpenRSI-Foundation/physics-commons/issues/4122). As of publication, the proposal awaits review and has no permanent PC number. This directory presents a proposed solution. No official checker verdict, formal verification or external peer review is claimed.

## Reading order

1. [Proof and verification guide in English](PROOF.md) gives the reduction, the two inequalities and the error argument.
2. [中文证明原稿](first/King.pdf) 给出平衡方程、尺度变换和延拓论证。[中文复核报告](audit/King_audit.pdf) 补充中心条件、坐标切换、接缝误差与定向舍入。计算部分以复核报告和第二套验证器为准。
3. [Directed-rounding checker](audit/verify.cpp) and [rational integral tables](audit/tables.py) implement the main check. [Recorded output](audit/records/sse.log) includes every retained cell. [The earlier implementation](first/) is preserved for comparison.

## Reproduce the main check

From the root of the repository, on x86-64 Linux with Python 3, GCC supporting C++17 and OpenMP, and about 1 GiB of temporary space, run

```sh
sha256sum -c SHA256SUMS
cd audit
sh run.sh
```

The default uses SSE2. On an AVX-512F machine, `sh run.sh avx` exercises the alternative rounding instructions. The optional `python3 radial.py` uses NumPy and SciPy to integrate the raw radial equations at 23 points. See [the reproduction notes](audit/README.md) for build details.

A complete run must exit successfully and report `PASS` for the full domain. The subsequent fault tests deliberately feed damaged trials to the checker. Their individual rejections are expected. The [test script](audit/fault_test.py) verifies those outcomes.

| Quantity | Local verification |
|---|---:|
| Parameter rectangles checked | 444 |
| Radial steps on those rectangles | 28,416 |
| Terminal rectangles | 31,095 |
| Terminal rectangles touching an outer edge | 5,195 |
| Certified threshold for $D$ on the trapezoid | $D>0.30$ |
| Certified threshold for $J$ on the two outer edges | $J<-0.01$ |

The two rounding modes share a verifier. The verifier reads trial polynomials generated using the first implementation, then checks their residuals and interfaces with its own arithmetic. The result concerns existence of the fixed-number curve through its first peak. It gives no global sign for $N_a$ and does not equate the peak with onset of radial instability.

**Tool disclosure.** OpenAI Codex assisted with the derivation, code generation, testing and preparation of the documents. The second implementation is a local cross-check within this project. Independent scrutiny of the analysis and code is welcome.
