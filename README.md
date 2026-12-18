# Pollard's Lambda Algorithm for SECP256K1 Curve (ρλ)

![C++](https://img.shields.io/badge/Language-C++-blue)
![Linux](https://img.shields.io/badge/Platform-Linux-white)
![Windows](https://img.shields.io/badge/Platform-Windows-blue)

## Fast Links:

[Main Index](https://github.com/lucaselblanc/pollardslambda/tree/main?tab=readme-ov-file#pollards-lambda-algorithm-for-secp256k1-curve-%CF%81%CE%BB)

[Description](https://github.com/lucaselblanc/pollardslambda/tree/main?tab=readme-ov-file#description)

[Benchmark](https://github.com/lucaselblanc/pollardslambda/tree/main#theoretical-benchmark-vcpu-v5e-8-224-vcores-672-gopss)

[Average K Factor](https://github.com/lucaselblanc/pollardslambda/tree/main#average-k-factor)

[Collision Types](https://github.com/lucaselblanc/pollardslambda/blob/main/README.md#collision-types--mathematical-formulation)

[Technical Features](https://github.com/lucaselblanc/pollardslambda/tree/main#technical-features)

[Distinguished Points](https://github.com/lucaselblanc/pollardslambda/tree/main#distinguished-points-dp)

[Delay Of Distinguished Points](https://github.com/lucaselblanc/pollardslambda/tree/main#delay-of-distinguished-points)

[Algorithm Complexity](https://github.com/lucaselblanc/pollardslambda/tree/main#algorithm-complexity)

[Negation Map](https://github.com/lucaselblanc/pollardslambda/tree/main#negation-map)

[Academic Paper References](https://github.com/lucaselblanc/pollardslambda/tree/main#academic-references)

[Prerequisites](https://github.com/lucaselblanc/pollardslambda/tree/main#prerequisites)

[Installation](https://github.com/lucaselblanc/pollardslambda/tree/main#installation)

[Commands](https://github.com/lucaselblanc/pollardslambda/tree/main#commands)

[External Libraries Used](https://github.com/lucaselblanc/pollardslambda/tree/main#external-libraries-used)

## Notice

 This project is still full CPU, migration to GPU is being analyzed.

## Description

 This repository contains a high-performance implementation of Pollard’s Lambda algorithm for solving the Elliptic Curve Discrete Logarithm Problem (ECDLP) on the secp256k1 curve.

#### Pollard's Lambda (ρλ)

The algorithm runs parallel pseudo-random walks over a centered interval $[-N/2,\, +N/2]$ using the **Gaudry–Schost / Galbraith–Ruprai** construction with elliptic curve equivalence classes $\{P, -P\}$ (Negation Map).

First, the target public key $Q$ is shifted to the midpoint $s$ of the search range, defining $H = Q - s \cdot G = n \cdot G$ with $n \in [-N/2,\, +N/2]$. Each walker maintains a point:

$$R = a \cdot G + b \cdot H$$

- **`G`** is the secp256k1 generator point.
- **`H`** is the midpoint-shifted target point ($H = n \cdot G$).
- **`b`** is a fixed binary scalar defining the walker type (**strictly constant** throughout the walk):
  - $b = 0$ (**Tame**, $T$): initialized uniformly in $|a| \le N/2$ ($R = a \cdot G$).
  - $b = 1$ (**Wild**, $W$): initialized uniformly in $|a| \le N/4$ anchored to $H$ ($R = a \cdot G + H$).
- **`a`** is the dynamic scalar accumulator. Because transition jumps are precomputed multiples of $G$ ($S_i = s_i \cdot G$), **only $a$ is updated at each step** ($a \leftarrow a \pm s_i \pmod{p_{\text{ord}}}$), with the sign determined by the parity of $y(R)$ so both points in $\{R, -R\}$ follow the same canonical walk.

The transition function selects steps from a precomputed table via MurmurHash3 avalanche mixing, with step sizes scaled to $N/4 \cdot \sqrt{\theta}$ and initial border margins set by **Lemma 1** of Galbraith & Ruprai ($m\sqrt{2/(3\pi\theta)}$) to minimize boundary loss.

When two distinct walks collide on the same $x$-coordinate ($R_1 = \pm R_2$), the private key $k_{\text{true}} = (n + s) \bmod p_{\text{ord}}$ is recovered in two ways:

1. **Tame & Wild Collision ($b_1 \neq b_2$, $|\Delta b| = 1$):**
   $$n \equiv a_T - a_W \pmod{p_{\text{ord}}} \quad (R_T = +R_W) \qquad \text{or} \qquad n \equiv -(a_T + a_W) \pmod{p_{\text{ord}}} \quad (R_T = -R_W)$$
   Yielding the classical Galbraith–Ruprai (Thm. 3 & 4) expected cost of $\sqrt{\pi N / 2} \approx 1.2533\sqrt{N}$ in the central region ($25\%\text{–}75\%$) and $\left(\frac{5\sqrt{2}}{4} - 1\right)\sqrt{\pi N} \approx 1.3604\sqrt{N}$ globally.

2. **Opposite-Sign Wild & Wild Collision ($b_1 = b_2 = 1$, $R_{W_1} = -R_{W_2}$):**
   $$(a_1 + n)\cdot G = -(a_2 + n)\cdot G \implies 2n \equiv -(a_1 + a_2) \pmod{p_{\text{ord}}} \implies n \equiv -(a_1 + a_2)\cdot 2^{-1} \pmod{p_{\text{ord}}}$$
   Because `secp256k1` has prime group order $p_{\text{ord}}$, $2^{-1} \bmod p_{\text{ord}}$ always exists. Whenever $W$ and $-W$ overlap (central $25\%\text{–}75\%$ region, $|x| < 0.25$), these extra collisions lower the expected cost to $\sqrt{\pi N / (3 - 4|x|)}$ — reaching **$\sqrt{\pi / 3}\sqrt{N} \approx 1.0233\sqrt{N}$** at the midpoint ($50\%$) and reducing the combined global average to **$\approx 1.2971\sqrt{N}$**.

## Theoretical Benchmark vCPU v5e-8 224 vcores (6.72 Gops/s)

<details>
<summary><strong>  Note:</strong></summary>

<sub><i>Performance metrics are governed by probabilistic Monte Carlo variables. Consequently, execution cycles will demonstrate natural stochastic fluctuation across independent iterations, asymptotically converging upon the expected mean K-factor of the algorithm.</i></sub>

</details>

```
5 bits ≈ 00:00:00
10 bits ≈ 00:00:00
15 bits ≈ 00:00:00
20 bits ≈ 00:00:00
25 bits ≈ 00:00:00
30 bits ≈ 00:00:00
35 bits ≈ 00:00:00
40 bits ≈ 00:00:00
45 bits ≈ 00:00:00
50 bits ≈ 00:00:00
55 bits ≈ 00:00:00
60 bits ≈ 00:00:00
65 bits ≈ 00:00:00
70 bits ≈ 00:00:04
75 bits ≈ 00:00:27
80 bits ≈ 00:02:37
85 bits ≈ 00:14:50
90 bits ≈ 01:23:58
95 bits ≈ 07:55:00
100 bits ≈ 1d 20:47:00
```

## Average k-Factor

The formal equation by van Oorschot and Wiener (1999) on paper: [P. C. Van Oorschot & M. J. Wiener (1999) - Parallel Collision Search with Cryptanalytic Applications](https://people.scs.carleton.ca/~paulv/papers/JoC97.pdf) for the expected total time of the Lambda method operating on a restricted interval is:

$T_\lambda = \left( \frac{2 \sqrt{b}}{m} + \frac{1}{\theta} \right) t$

In this architecture, the search executes an unbiased **one-dimensional Brownian motion (diffusion)** over a centered interval $\mathcal{I} = [-W/2, +W/2]$ using the Gaudry-Schost / Galbraith-Ruprai framework with Negation Map symmetry ($P \sim -P$).

The theoretical solution bounds derived from the birthday paradox distribution are:

- **Theoretical Median (Center `25%–75%` of Range):**
  $$k_{50} = \sqrt{2 \ln(2)} \approx 1.1774$$

- **Theoretical Mean (Center `25%–75%` of Range):**
  $$k_{\text{mean}} = \sqrt{\frac{\pi}{2}} \approx 1.2533$$

- **Theoretical Median (Borders `0%–25%` or `75%–100%` of Range):**
  $$k_{50} = 4(\sqrt{2} - 1)\sqrt{\ln(2)} \approx 1.3787$$

- **Theoretical Mean (Borders `0%–25%` or `75%–100%` of Range):**
  $$k_{\text{mean}} = 2(\sqrt{2} - 1)\sqrt{\pi} \approx 1.4676$$

- **Theoretical Global Median (`0%–100%` of Range):**
  $$k_{50} = \left(\frac{5\sqrt{2}}{4} - 1\right) 2\sqrt{\ln(2)} \approx 1.2781$$

- **Theoretical Global Mean (`0%–100%` of Range — Galbraith & Ruprai, Thm. 4):**
  $$k_{\text{mean}} = \left(\frac{5\sqrt{2}}{4} - 1\right)\sqrt{\pi} \approx 1.3604$$

$$\mathbb{E}[\text{ops}] \approx \sqrt{\frac{\pi}{2}} \sqrt{W} \approx 1.2533 \sqrt{W}$$

This value represents the theoretical efficiency boundary predicted for parallel collision search when elliptic curve symmetry reduction is applied through the Negation Map.

The observed k-factor is the result of the combined effect of multiple engineering optimizations:

- Negation Map optimization.

- Parallel collision search architecture.

- Optimized random walk distribution.

- Distinguished Points collision detection.

- Cache-aware precomputed step windows.

- Efficient walker synchronization.

- Batch Jacobian-to-Affine conversion.

Shows that the implementation operates below the theoretical average bound expected for the generic optimized Pollard's Lambda model, approaching practical optimal performance under real execution conditions.

Lower-than-average k-factor values may still occur due to the statistical nature of random walks, where some searches benefit from favorable trajectory convergence and collision timing.

## Collision Types & Mathematical Formulation

Using the shifted target point $Q' = Q - s \cdot G$ (where $s$ is the midpoint of the search interval), we seek $n \in [-N/2,\, +N/2]$ such that $Q' = n \cdot G$. Each walker tracks a state $(a, b)$ representing $R = a \cdot G + b \cdot Q'$ over equivalence classes $\{R, -R\}$ (which share the same $x$-coordinate):

- **Tame ($T$):** $b = 0,\; |a| \le N/2 \implies R_T = a_T \cdot G$
- **Wild ($W$):** $b = 1,\; |a| \le N/4 \implies R_W = (a_W + n) \cdot G$

When two distinct walks collide on the same $x$-coordinate ($R_1 = \pm R_2$), two useful collision types can solve the discrete logarithm:

### 1. Tame & Wild Collision ($b_1 \neq b_2$)

A Tame walker collides with a Wild walker ($|\Delta b| = 1$). Depending on the relative sign of their $y$-coordinates in $\{R, -R\}$:

- **Same sign ($R_T = +R_W$):**
  $$a_T \equiv a_W + n \pmod{p_{\text{ord}}} \implies n \equiv a_T - a_W \pmod{p_{\text{ord}}}$$

- **Opposite sign ($R_T = -R_W$):**
  $$a_T \equiv -(a_W + n) \pmod{p_{\text{ord}}} \implies n \equiv -(a_T + a_W) \pmod{p_{\text{ord}}}$$

The private key is then recovered as $k = (n + s) \bmod p_{\text{ord}}$.

**Expected Operations — Galbraith & Ruprai (PKC 2010, Theorems 3 & 4):**
Let $x = n / N \in [-0.5,\, +0.5]$ denote the normalized key position:

- **Center (`25%–75%`, $|x| \le 0.25$):**
  $$E_{\text{TW}}(x) = \sqrt{\frac{\pi N}{2}} \approx 1.2533\sqrt{N}$$

- **Borders (`0%–25%` or `75%–100%`, $0.25 < |x| \le 0.5$):**
  $$E_{\text{TW}}(x) = \frac{1}{2}\sqrt{\frac{\pi N}{\tfrac{3}{4} - |x|}}$$

- **Global Average (`0%–100%`):**
  $$E_{\text{TW}} = \left(\frac{5\sqrt{2}}{4} - 1\right)\sqrt{\pi N} \approx 1.3604\sqrt{N}$$

---

### 2. Wild & Wild Collision ($b_1 = b_2 = 1$)

Two Wild walkers collide on the same $x$-coordinate:

- **Same sign ($R_{W_1} = +R_{W_2}$):** $n$ cancels out ($a_1 \equiv a_2$), producing a trivial/fruitless collision.
- **Opposite sign ($R_{W_1} = -R_{W_2}$):** occurs whenever $W$ and $-W$ overlap (inside the central `25%–75%` region, $|x| < 0.25$):
  $$(a_1 + n) \cdot G = -(a_2 + n) \cdot G \implies 2n \equiv -(a_1 + a_2) \pmod{p_{\text{ord}}}$$

Because `secp256k1` has prime group order $p_{\text{ord}}$ ($\gcd(2, p_{\text{ord}}) = 1$), $n$ is recovered directly using the modular inverse of $2$:

$$n \equiv -(a_1 + a_2) \cdot 2^{-1} \pmod{p_{\text{ord}}}$$

**Combined Expected Operations (Tame–Wild + Wild–Wild):**

- **Center (`25%–75%`, $|x| < 0.25$):**
  $$E_{\text{total}}(x) = \sqrt{\frac{\pi N}{3 - 4|x|}}$$
  At the exact midpoint (`50%`, $x = 0$), this reaches:
  $$k_{\text{mean}} = \sqrt{\frac{\pi}{3}} \approx 1.0233, \qquad k_{50} = \sqrt{\frac{4\ln(2)}{3}} \approx 0.9614$$

- **Borders (`0%–25%` or `75%–100%`, $|x| \ge 0.25$):** $W \cap (-W) = \emptyset$, so Wild–Wild collisions vanish and complexity follows $E_{\text{TW}}(x)$.

- **Combined Global Average (`0%–100%`):**
  $$k_{\text{mean}} \approx 1.2971, \qquad k_{50} \approx 1.2185$$

## Implementation Highlights

- Multi-threaded walkers.

- Cache-aware tables.

- Batch inversion.

- Snapshot recovery.

- Distinguished Point system.

- Negation Map optimization.

## Technical Features

#### Batch Jacobian-to-Affine (Montgomery Trick)

 Inversions in finite fields are computationally expensive. Both versions utilize Batch Inversion, processing multiple walkers simultaneously. This allows the algorithm to perform only one modular inversion per batch, converting Jacobian coordinates to Affine at a fraction of the usual cost, only the x coordinate is calculated to maintain efficiency.

#### Snapoints / Resumable Search State

 The entire search state: walker positions, scalar coefficients, and the
distinguished-point table, can be saved to disk and restored exactly where it left off. Saves are written atomically via a PID-namespaced temporary file promoted by a single `rename(2)`, with `fsync` on both the file and its parent directory before commit, guaranteeing full recovery even after a hard power loss. Every snapshot carries an integrity checksum and is validated against the current run parameters before any state is touched, so neither corruption nor a configuration mismatch can produce a silent incorrect resume.

#### Pre-Computed Points ```windowSize``` in L1/L2/L3 Caches

 The step window is dynamically adjusted according to the processor's cache behavior. While small searches benefit from larger entropy tables, large searches prioritize lower latency cache access, making the ultimate objective to perfectly balance step entropy and memory locality.

#### Distinguished Points (DP)

 The Distinguished Points strategy is a memory-saving filter. Instead of storing every step of the walk (which would crash your RAM), the algorithm only saves points that satisfy a specific condition: the first d bits of the x coordinate must be zero. When two walkers hit the same DP, a collision is found and the private key is recovered.
 
​The Trade-off:

More DP bits:

- Lower RAM usage.

- Slower detection.

Fewer DP bits:

- Faster detection.

- Higher RAM usage.

#### Delay Of Distinguished Points

 When a walker begins traversing a path already explored by another walker, a collision will be delayed if the distinguished points filter condition is not met for both walkers. The delay will be overcome after the distinct points are recorded in the dp table. The higher the dp value, the greater the delay for a collision to be detected and recorded by the hashmap, this inherent delay directly affects the algorithm's empirical k-factor. While the actual path convergence is dictated by the birthday paradox, the delayed detection forces walkers to perform additional operations before the collision is logged. Since the k-factor measures the total steps taken against the theoretical expectation, this DP overhead naturally inflates the final result. To mitigate this, it would be necessary to disable the dp filter, but this would cause excessive RAM usage and would not be worth the effort, and would ruin the performance. This delay is a necessary evil when using distinct points.

Theoretical Calculus:

```
unsigned long long RAM_BYTES = (unsigned long long)sysconf(_SC_PAGESIZE) * (unsigned long long)sysconf(_SC_AVPHYS_PAGES);

int dp = ((key_range - 1) / 2.0) - std::log2((double)RAM_BYTES / sizeof(DPEntry));
```

Simple Abstraction:

```
int dp = (key_range - 1) >> 2;
```

## Algorithm Complexity

For an interval of width $N$, the asymptotic time complexity is $\Theta(\sqrt{N})$ group operations. While Big-O notation absorbs constant factors, the **Galbraith–Ruprai** construction with **Negation Map** equivalence classes ($\{P, -P\}$) significantly improves the leading constant over standard Gaudry–Schost ($\approx 2.08\sqrt{N}$):

- **Time Complexity (Expected Group Operations):**
  - **Tame–Wild only (Galbraith & Ruprai, Thm. 4):** $\approx 1.3604\sqrt{N}$ globally ($\approx 1.2533\sqrt{N}$ in the central $25\%\text{–}75\%$ region).
  - **Combined with opposite-sign Wild–Wild collisions:** $\approx 1.2971\sqrt{N}$ globally (reaching $\approx 1.0233\sqrt{N}$ at the exact midpoint).
  - **Parallel Execution ($m$ cores, DP density $\theta = 2^{-d}$):** following van Oorschot & Wiener, the expected wall-clock time scales linearly with $m$:
    $$T \approx \left(\frac{k_{\text{mean}}\sqrt{N}}{m} + \frac{1}{\theta}\right) t$$
    where $t$ is the average time per group operation.

- **Space Complexity (RAM):**
  - With Distinguished Points of density $\theta = 2^{-d}$, only a fraction $\theta$ of visited points are stored, reducing memory from $O(\sqrt{N})$ to **$O(\theta\sqrt{N})$**.

Bounding the step sizes and initial margins via **Lemma 1** ($m\sqrt{2/(3\pi\theta)}$) does not change the asymptotic class, but keeps the walks tightly confined to the target intervals so empirical performance stays within $\sim 1\%$ of the theoretical constant.

## Walker Architecture

Each walker stores its current elliptic curve position and scalar state. Multiple independent walkers explore different trajectories simultaneously. This design enables large-scale CPU parallelization.

## Negation Map

The implementation applies elliptic curve negation symmetry (equivalence classes of size 2):

$$P = (x, y) \qquad \sim \qquad -P = (x, -y \bmod p)$$

Because both points share the same $x$-coordinate, they are treated as the same state during the search. Halving the effective state space improves the expected leading constant by a factor of $\sqrt{2}$ over standard Gaudry–Schost (from $\approx 2.08\sqrt{N}$ down to $\approx 1.3604\sqrt{N}$ globally for Tame–Wild, or $\approx 1.2971\sqrt{N}$ when combined with opposite-sign Wild–Wild collisions).

Under the Negation Map, steps are signed ($\pm s_i$) based on the coordinate parity ($y \bmod 2$), turning the scalar accumulation into an unbiased **one-dimensional random walk (diffusion)** with $\mathbb{E}[\Delta a] = 0$ and step variance $\sigma^2 = \mathbb{E}[s_i^2]$.

To mitigate fruitless 2-cycles ($P \to -P \to P$) and higher-order loops, the engine deploys deterministic 2-cycle avoidance alongside Brent's cycle detection. Walkers dispersing across the centered interval $[-N/2, +N/2]$ follow the Rayleigh/birthday distribution, converging in the central region ($25\%\text{–}75\%$) around $k_{50} = \sqrt{2 \ln(2)} \approx 1.1774$ (median) and $k_{\text{mean}} = \sqrt{\frac{\pi}{2}} \approx 1.2533$ (mean) for Tame–Wild, and down to $k_{\text{mean}} = \sqrt{\frac{\pi}{3}} \approx 1.0233$ at the midpoint when opposite-sign Wild–Wild collisions occur.

Due to the stochastic nature of Monte Carlo walks, individual runs with $k < 1.1774$ naturally occur when trajectories collide early and trigger a Distinguished Point (DP) with minimal delay, while the long Rayleigh tail accounts for higher percentiles ($80\%\text{–}95\%$) without affecting algorithmic correctness.

## Academic References

[J. M. Pollard - Monte Carlo methods for index computation (mod p) (1978)](https://www.ams.org/journals/mcom/1978-32-143/S0025-5718-1978-0491431-9/S0025-5718-1978-0491431-9.pdf)

[Richard P. Brent - An improved Monte Carlo factorization algorithm (1980)](https://maths-people.anu.edu.au/~brent/pd/rpb051i.pdf)

[Peter L. Montgomery - Speeding the Pollard and Elliptic Curve Methods of Factorization (1987)](https://www.ams.org/journals/mcom/1987-48-177/S0025-5718-1987-0866113-7/S0025-5718-1987-0866113-7.pdf)

[P. C. Van Oorschot & M. J. Wiener - Parallel Collision Search with Cryptanalytic Applications (1999)](https://people.scs.carleton.ca/~paulv/papers/JoC97.pdf)

[Gaudry & Schost - A low-memory parallel version of Matsuo, Chao and Tsujii's algorithm (2004)](https://cs.uwaterloo.ca/~eschost/publications/ants.pdf)

[Galbraith & Ruprai - Using Equivalence Classes to Accelerate Solving
the Discrete Logarithm Problem in a Short
Interval (2010)](https://eprint.iacr.org/2010/615.pdf)

[A variant of the Galbraith–Ruprai algorithm for discrete logarithms with improved complexity (2018)](https://link.springer.com/article/10.1007/s10623-018-0492-3)
                                      
[SECG - SEC 2: Recommended Elliptic Curve Domain Parameters (secp256k1 specification) (2010)](https://www.secg.org/sec2-v2.pdf)

## Prerequisites

- g++
- libssl-dev

## Installation

1. Clone this repository:
    ```bash
    ~/$ git clone https://github.com/lucaselblanc/pollardslambda.git
    ```

2. Install the necessary libraries:
    ```bash
    sudo apt update
    sudo apt install build-essential -y
    sudo apt install libssl-dev -y
    ```

3. Compile the project:
    ```bash
    ~/$cd pollardslambda
    ```

    ```bash
    ~/pollardslambda$ make
    ```

4. Run the program:
    ```bash
    ~/pollardslambda$ ./lambda <compressed public key(hex)> <key range(int)> <walkers(int)> <OPTIONAL DP(int)> <OPTIONAL Threads(int)> <OPTIONAL snaptime(int)>
    ```

    Replace `<compressed public key>` with the point \(G\) on the secp256k1 curve multiplied by your private key value, and `<key range>` with the size of the search interval for \(k\).

    Example usage:
    ```bash
    ~/pollardslambda$ ./lambda --pubkey 02145d2611c823a396ef6712ce0f712f09b9b4f3135e3e0aa3230fb9b6d08d1e16 --keyrange 135 --walkers 1000000 --dp 12 --t 8 --snaptime 0
    ```

## Commands

 The random walk begins using the public point of the compressed public key as the parameter H, the target private key range for initializing the initial probability space, and the optional distinguished points parameter, which will be calculated automatically if not defined:

```bash
~/pollardslambda$ ./lambda <compressed public key> <key range> <walkers> <dp bits> <threads> <snaptime>
```

--pubkey: The public key derived from the private key (discrete logarithm k) G = Q.

--keyrange: The range covering the regions of the elliptic curve where the discrete logarithm k resides.

--walkers: The walkers have the mission of traversing the elliptic curve point by point, they carry information such as the current point R and the coefficients a and b used to recover k in the event of a collision.

--dp: The Distinguished Points strategy is a memory-saving filter. Instead of storing every step of the walk (which would crash your RAM).

--t: Number of CPU threads/cores used to run the program.

--snaptime: Interval between each progress save, ```--snaptime 0``` don't save anything.

## External Libraries Used

"secp256k1.h" ```Lucas Leblanc```
"parallel_hashmap/phmap.h" ```Gregory Popovitch```

## Contributing

Contributions are welcome! Feel free to open issues or submit pull requests.

## Add a Star: <a href="https://github.com/lucaselblanc/pollardslambda/stargazers"><img src="https://img.shields.io/github/stars/lucaselblanc/pollardslambda?style=flat-square" alt="GitHub stars" style="vertical-align: bottom; width: 65px; height: auto;"></a>

## Donations: bc1q9zexzt8yp3nnnpvqdfe67zrd3jw0e9g48y4ywy

## License

This project is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.

<p align="center">
  <a href="https://github.com/lucaselblanc">
    <img src="https://readme-typing-svg.demolab.com?font=Georgia&size=18&duration=2000&pause=100&multiline=true&width=500&height=80&lines=Lucas+Leblanc;Programmer+%7C+Student+%7C+Cyber+Security;+%7C+Android+%7C+Apps" alt="Typing SVG" />
  </a>
</p>

<a href="https://github.com/lucaselblanc">
    <img src="https://github-stats-alpha.vercel.app/api?username=lucaselblanc&cc=22272e&tc=37BCF6&ic=fff&bc=0000">
</a>

- 🔭 I’m currently working on [Pollard's Lambda Algorithm](https://github.com/lucaselblanc/pollardslambda/)

- 🚀 I’m looking to collaborate on: [Cyber-Security](https://play.google.com/store/apps/details?id=com.hashsuite.droid)

- 📝 I regularly read: [Monte Carlo methods for index computation (mod p)](https://www.ams.org/journals/mcom/1978-32-143/S0025-5718-1978-0491431-9/S0025-5718-1978-0491431-9.pdf)

- 📄 Know about my experiences: [https://www.linkedin.com/in/lucas-leblanc-215594208](https://www.linkedin.com/in/lucas-leblanc-215594208)

<br>

## GitHub Stats

<img src="https://streak-stats.demolab.com?user=lucaselblanc&theme=dracula"/>

<h3 align="left">Connect with me:</h3>
<p align="left">
<a href="https://www.linkedin.com/in/lucas-leblanc-215594208" target="blank"><img align="center" src="https://raw.githubusercontent.com/rahuldkjain/github-profile-readme-generator/master/src/images/icons/Social/linked-in-alt.svg" alt="lucas-leblanc-215594208" height="30" width="40" /></a>
<a href="https://www.youtube.com/@noclipstudiobr" target="blank"><img align="center" src="https://raw.githubusercontent.com/rahuldkjain/github-profile-readme-generator/master/src/images/icons/Social/youtube.svg" alt="@noclipstudiobr" height="30" width="40" /></a>
<a href="https://discord.gg/https://discord.gg/wXqcJDHht8" target="blank"><img align="center" src="https://raw.githubusercontent.com/rahuldkjain/github-profile-readme-generator/master/src/images/icons/Social/discord.svg" alt="https://discord.gg/wXqcJDHht8" height="30" width="40" /></a>
</p>

<h3 align="left">Languages and Tools:</h3>
<p align="left"> <a href="https://developer.android.com" target="_blank" rel="noreferrer"> <img src="https://raw.githubusercontent.com/devicons/devicon/master/icons/android/android-original-wordmark.svg" alt="android" width="40" height="40"/> </a> <a href="https://www.cprogramming.com/" target="_blank" rel="noreferrer"> <img src="https://raw.githubusercontent.com/devicons/devicon/master/icons/c/c-original.svg" alt="c" width="40" height="40"/> </a> <a href="https://www.w3schools.com/cpp/" target="_blank" rel="noreferrer"> <img src="https://raw.githubusercontent.com/devicons/devicon/master/icons/cplusplus/cplusplus-original.svg" alt="cplusplus" width="40" height="40"/> </a> <a href="https://www.w3schools.com/cs/" target="_blank" rel="noreferrer"> <img src="https://raw.githubusercontent.com/devicons/devicon/master/icons/csharp/csharp-original.svg" alt="csharp" width="40" height="40"/> </a> <a href="https://www.python.org" target="_blank" rel="noreferrer"> <img src="https://raw.githubusercontent.com/devicons/devicon/master/icons/python/python-original.svg" alt="python" width="40" height="40"/> </a> <a href="https://www.cprogramming.com/" target="_blank" rel="noreferrer"> <img src="https://raw.githubusercontent.com/devicons/devicon/master/icons/firebase/firebase-original.svg" alt="firebase" width="40" height="40"/> </a> <a href="https://www.linux.org/" target="_blank" rel="noreferrer"> <img src="https://raw.githubusercontent.com/devicons/devicon/master/icons/linux/linux-original.svg" alt="linux" width="40" height="40"/> </a> <a href="https://unity.com/" target="_blank" rel="noreferrer"> <img src="https://www.vectorlogo.zone/logos/unity3d/unity3d-icon.svg" alt="unity" width="40" height="40"/> </a> </p>
