# Heat-location-from-a-circuit
This research investigated whether the tiny electrical fluctuations produced by warm resistors could reveal which parts of a circuit are hottest.

# Hidden temperature profiles in the Johnson noise of an RC ladder

Thomas Doherty, with computational and theory assistance from Codex (OpenAI)

The bounds in sections 1–3 are derived for an ideal circuit. The finite examples in sections 2 and 4 were checked with integer and rational arithmetic. Section 5 uses a published battery model and measured cell spectra. [Code, data and detailed proofs](subjects/physics/ladder_noise/REPRODUCTION.md) are included.

---

## Summary

A resistor's voltage noise gives its temperature [1]. Put several resistors in series and the low-frequency noise gives their mean temperature. Now connect a capacitor from each internal junction to ground. As the frequency increases, progressively less of the noise from the far end reaches the input. Can the whole temperature profile be recovered by measuring the noise spectrum?

With exact data, yes. The difficulty is how closely two different temperature profiles can agree over the **entire spectrum**.

- In a chain of six equal resistors, the second resistor from ground can be **1 K hotter** while the noise temperature at the input changes by less than **4 µK** at every frequency. Both temperature profiles can be strictly increasing.
- Measuring both ends helps considerably. Even so, in a chain of sixteen resistors the hottest site can move from the eighth to the ninth while the two-ended signal differs by less than **4 µK at every frequency and every time during cooling**.
- A suitable choice of capacitors changes the growth of the inverse error from exponential to polynomial. The minimum required range of capacitor values, and independently the minimum frequency span, are both of order exp[Θ(N/log N)].

## Definitions

- N equal resistors are connected in series, with a capacitor from each internal junction to a common ground. In a one-ended measurement the left end is grounded and the voltage noise is read at the right end. Resistors are numbered from the left.
- The **noise temperature** is the measured voltage noise power spectral density divided by $4k_B\operatorname{Re}Z$. With independent classical Johnson sources it is a weighted mean of the resistor temperatures. The weights are the fractions of power dissipated in the resistors when the same port is driven [1, 2].
- **Two-ended measurement** includes both voltage spectra and their complex cross-spectrum. Any linear combination of the two voltages can be used, normalized by its own equilibrium noise per kelvin.
- **Inverse gain K** is the largest possible temperature difference at a single resistor divided by the largest noise-temperature difference over the allowed readings, maximized over pairs of profiles. When cooling is observed, the numerator refers to the initial temperatures.

## 1. Which resistor is hardest to measure?

Take equal resistors R and equal capacitors C. Set n = N − 1, w = 2πfRC and s = iw. With the current in the first resistor set to one, successive branch currents are

$$p_0=1,\qquad p_1=1+s,\qquad p_{j+1}=(2+s)p_j-p_{j-1}.$$

Put $P_j(w^2)=|p_j(iw)|^2$. The noise temperature is

$$Y(w)=\frac{\sum_{j=0}^n T_{j+1}P_j(w^2)}{\sum_{j=0}^n P_j(w^2)}.$$

Each $P_j$ has degree j and leading coefficient one. Multiplying by the known denominator and interpolating at N distinct frequencies therefore determines all N temperatures.

**Result.** For N ≥ 4, over the full frequency range, the largest inverse error occurs at the **second resistor from ground**. Its gain grows as

$$K=\Theta\left(n^{-3/2}\left[\frac{(9+\sqrt{17})^2}{4}\right]^n\right).$$

**Why the second?** The first two resistors contribute almost equally at low frequencies and very little at high frequencies. Changes at the remaining sites can cancel most of the difference. More precisely, the inverse polynomial coefficients alternate in sign. Alternating errors at the extrema of a rational Chebyshev function [3] attain every inverse row bound simultaneously. Comparing the row sums puts the second above the first and all subsequent rows in decreasing order.

**Example.** Six resistors, temperatures in kelvin.

|Resistor from ground|A|B|
|---:|---:|---:|
|1|300.4052864483|299.5947135517|
|2|300.5000000000|301.5000000000|
|3|302.1041693347|301.8958306653|
|4|302.9902110552|303.0097889448|
|5|304.0003470807|303.9996529193|
|6|304.9999980116|305.0000019884|

The maximum difference in Y is at most 3.977 µK for the values as printed. All 719 other permutations of the six temperature differences gave at least 694 µK at six test frequencies.

## 2. Can the hidden temperatures be seen during cooling?

Turn the heat sources off at t = 0 and hold the ends at fixed temperatures. For equal heat capacities and equal thermal conductances between neighbours, the difference a between two profiles evolves as

$$a(t)=e^{-tL}a(0),\qquad (La)_j=2a_j-a_{j-1}-a_{j+1}.$$

Time is in units of heat capacity divided by neighbour conductance. In one twelve-site example the largest two-ended signal rose from 79.76 to 257.80 µK during cooling. The mean temperature difference remained exactly zero by symmetry.

**Result.** Even with both ends observed continuously, the worst-case inverse gain grows at least exponentially with N for a uniform chain. Two competing effects give the bound. A rapidly alternating temperature difference cancels in the electrical averages while it is far from the ends. Heat diffusion smooths it away before it reaches them.

**Example.** Two sixteen-site profiles start in steady states with 300 K baths, positive interior heating, the same total heating and the same heat flow into each bath. Their initial temperature difference in kelvin, rounded here, is

$$\begin{aligned}
 &(0,\ 0,\ -0.001131,\ 0.014108,\ -0.084133,\ 0.297150,\ -0.670484,\ 1,\\
 &-1,\ 0.670484,\ -0.297150,\ 0.084133,\ -0.014108,\ 0.001131,\ 0,\ 0).
\end{aligned}$$

The hottest resistor changes places. The maximum separation of the two noise temperatures, including the cross-spectrum and the entire cooling transient, is bounded by **3.991955 µK** for the unrounded pair.

**Check over continuous time.** Put $P=I-L/32$. The cooling profile is a weighted average of $P^k a(0)$ with Poisson weights of mean 32t. For the first 281 powers, positivity of two polynomial matrices was checked over the full frequency axis by integer subdivision. After that, every entry was already below the bound and averaging could only reduce the maximum.

## 3. How unequal do the capacitors have to be?

Let D be the largest capacitance divided by the smallest. Allow both terminals to be measured, with no access to the interior.

**Result.** To keep K below a fixed power of N, log D must grow at least as fast as N/log N. The same lower bound holds for the logarithm of the ratio of the highest to the lowest positive sampling frequency, even if a separate DC reading is available.

**A construction attaining both orders.** One end suffices. From ground toward the input choose

$$C_j=C_0 e^{-hj},\qquad 2\pi f_i RC_0=e^{h(i-1/2)},\qquad h=a/\log N,$$

with a fixed a > 0, j = 0,…,N − 2 and i = 0,…,N − 1.

The current recurrence now gives a convolution for the increments of the squared currents. Inverting it and interpolating on the geometric frequency grid bounds K by a constant times $N^{1+\pi^2/a}(\log N)^{3/2}$. The exponent is an upper bound. The required ranges can still be very large.

**Order matters.** With six resistors, all 120 arrangements of capacitor values 16, 8, 4, 2, 1 were tested. Descending order from ground gave the smallest full-band gain, 802. Reversing the same five capacitors gave 5.82 billion.

## 4. How much does an extra connection buy?

|Six resistors|Inverse gain|
|---|---:|
|One end, equal parts|251,457|
|Ground either end and measure the other|126.46–126.62|
|Both ends and the cross-spectrum|57.10–57.17|
|Selectable grounds at internal junctions|11|

Grounding an internal junction makes the low-frequency reading the mean of the remaining resistors up to the input. If $M_m$ is the mean of the last m resistors, the temperature of the next resistor added is $mM_m-(m-1)M_{m-1}$. The largest error multiplier is **2N − 1**. This is also the infimum over all fixed capacitor choices for one-ended sensing.

**Fewer switches.** For eight equal resistors, all 127 nonempty sets of internal ground switches were checked. With frequency information, five switches attain the same gain of 15 as all seven. The unique five-switch choice is the five junctions nearest ground. Every four-switch choice has gain above 73.

## 5. A related question for batteries

Can two cells have the same surface and mean temperatures but different peak temperatures and almost the same impedance?

**Pouch-cell model.** Using the fitted temperature-dependent circuit of Dai, Jiang & Wei [4], 51 equal-area layers were combined in parallel. Two steady conduction profiles have both surfaces at 10 °C, the same mean of 15.927 °C and the same heat flux at each surface. One reaches **21 °C** at the centre, the other **20 °C**. The largest calculated impedance difference over 1,201 frequencies from 0.01 Hz to 10 kHz was 0.323 µΩ. Raising every layer by 1 °C gave 258.88 µΩ.

**Control with measured spectra.** A series pack was assembled numerically from six different LFP cells in BIT-EIS [5]. Cancellation was much weaker. A redistribution giving a peak difference of 284 µΩ on one group of sweeps gave 2,126 µΩ on another group from the same six cell labels.

# Diagram

+-[R0]-+-[R1]-+-[R2]-+-[R3]-+-[R4]-+-[R5]-o V
|      |      |      |      |      |
|     ---    ---    ---    ---    ---
|     --- C  --- C  --- C  --- C  --- C
|      |      |      |      |      |
+------+------+------+------+------+------o GND

## 6. Relation to prior work and limits

- Johnson noise thermometry and the relation between noise covariance and dissipated power are established [1, 2]. The inverse problem here asks how accurately individual temperatures can be recovered when the circuit is known.
- Recovery of an initial temperature from later point measurements has been studied by DeVore & Zuazua [6]. The observations here are frequency-dependent spatial averages. The error bound is uniform over all observation times.
- The electrical components are held fixed between profiles. Temperature-dependent resistance, correlated sources, contact noise and finite acquisition time can change the result. The cooling calculation grants an instantaneous spectrum at every time.
- The battery calculation uses active impedance. The internal profiles are constructed, and no experimental detection threshold follows from the model.

## References

1. Qu et al., [Johnson Noise Thermometry](https://pmc.ncbi.nlm.nih.gov/articles/PMC11194799/), Meas. Sci. Technol. **30** (2019).
2. M. Corbett, F. Guevara Vasquez, A. Royzman, G. Yang, [Discrete inverse problems with internal functionals](https://arxiv.org/abs/2407.13955) (2024).
3. S. Tashev, [Chebyshev Rational Functions](https://www.math.bas.bg/mathmod/Proceedings_CTF/CTF-2002/files_CTF-2002/P2-39-Tashev.pdf), Constructive Theory of Functions, Varna, 425–432 (2003).
4. H. Dai, B. Jiang, X. Wei, [Impedance Characterization and Modeling of Lithium-Ion Batteries Considering the Internal Temperature Gradient](https://doi.org/10.3390/en11010220), Energies **11**, 220 (2018).
5. Z. Lin et al., [BIT-EIS measurements](https://github.com/linzk-bit/bit-eis-vary-temperature-dataset/tree/86391c2a8bec9f64a256baef891c6585c69eab84), [Journal of Energy Chemistry](https://doi.org/10.1016/j.jechem.2025.08.018) (2025).
6. R. DeVore, E. Zuazua, [Recovery of an initial temperature from discrete sampling](https://doi.org/10.1142/S0218202514500262), Math. Models Methods Appl. Sci. **24**, 2487–2501 (2014).
