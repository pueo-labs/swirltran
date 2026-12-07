# Display: random numbers, colour, packing

Notation: [math.md](../math.md#notation-defined-once). None of this is physics; it is exact integer arithmetic and fixed colour maths, so every item is checkable bit for bit or to a stated rounding.

## 1. Random source in standard Fortran (no unsigned type)

Fortran has no unsigned integers and signed overflow is undefined. The generator therefore keeps each 32-bit word in an `integer(int64)` in $`[0,2^{32})`$, so no product leaves the 64-bit range, and masks with `iand(x, m32)`, `m32 = 4294967295_int64`.

**xoshiro128\*\*** (Blackman and Vigna, 2018; public domain): state $`s_0,\dots,s_3`$ (32-bit words), one step is

```text
result = rotl(s1 * 5, 7) * 9
t  = s1 << 9
s2 = s2 xor s0 ;  s3 = s3 xor s1 ;  s1 = s1 xor s2 ;  s0 = s0 xor s3
s2 = s2 xor t  ;  s3 = rotl(s3, 11)
```

with all arithmetic modulo $`2^{32}`$. The two multiplications are by $`5`$ and $`9`$ only, so $`5s_1\lt 2^{35}`$ and $`9\cdot(\cdot)\lt 2^{35}`$ fit in `int64` before masking. Period $`2^{128}-1`$. Rotation: `rotl(x,k) = iand(ior(shiftl(x,k), shiftr(x,32-k)), m32)`, standard Fortran 2008 bit intrinsics.

**General 32-bit multiply** (needed for the seeding hash): split one factor, $`ab\bmod2^{32}=\big(a\cdot b_{\rm lo}+((a\cdot b_{\rm hi})\bmod2^{16})\ll16\big)\bmod2^{32}`$, with $`b_{\rm lo}=b\bmod2^{16}`$, $`b_{\rm hi}=\lfloor b/2^{16}\rfloor`$; both partial products are below $`2^{48}`$ (**derived**).

**Seeding.** A 32-bit Weyl sequence $`w\leftarrow w+\mathtt{9e3779b9}`$ passed through the murmur3 finalizer $`h\leftarrow h\oplus(h\gg16)`$, $`h\leftarrow h\cdot\mathtt{85ebca6b}`$, $`h\leftarrow h\oplus(h\gg13)`$, $`h\leftarrow h\cdot\mathtt{c2b2ae35}`$, $`h\leftarrow h\oplus(h\gg16)`$ fills the four state words (never all zero). **Per-image streams**: the authors' `jump()` advances $`2^{64}`$ steps, so each coarray image takes the stream after $`i`$ jumps, with no overlap for up to $`2^{64}`$ images of $`2^{64}`$ draws.

**Uniform floats.** `real32`: top 24 bits of a draw times $`2^{-24}`$, exact in `real32`, range $`[0,1)`$. `real64`: $`53`$ bits from two draws, $`(a\cdot2^{26}+b)\cdot2^{-53}`$ with $`a`$ 27 bits, $`b`$ 26 bits. Both are exactly representable, so uniform draws are bit-identical across compilers and optimization levels (integer ops are exact, the conversion is exact). **Box-Muller is not**: `log`, `sqrt`, `cos` differ in the last bits between compilers, so normal variates may not enter any checksummed path (use sums of uniforms, or an own correctly-ordered series, if a Gaussian is needed under a checksum).

**Counter-based noise inside `do concurrent`.** A stateful generator cannot be shared across iterations. For the noise demo and scene generators use a stateless hash of $`(i,j,\text{step},\text{seed})`$ built from the same finalizer, e.g. $`h=\mathrm{fmix}\big(\mathrm{fmix}(\mathrm{fmix}(\text{seed}+i)+j)+\text{step}\big)`$ (a candidate; the oracle below decides whether it ships): each cell's value is independent of the loop order, so the result is identical for serial, vectorized and parallel execution.

*Checked* (the Fortran implementation against the authors' C reference compiled on the box, same seeds): the first $`6`$ raw outputs from state $`\{12345678,\,9abcdef0,\,0fedcba9,\,87654321\}_{16}`$, the $`3`$ outputs after a `jump`, and the seeded state for seed $`42`$ with its next $`3`$ outputs: all $`16`$ lines identical. Statistics, seed $`7`$, $`10^6`$ draws: $`\chi^2=249.9`$ on the top byte ($`255`$ degrees of freedom, expected $`255\pm23`$); uniform64 mean $`0.499946`$, variance $`0.083230`$ (expected $`0.5`$ and $`0.083333`$; standard error of the mean $`2.9\times10^{-4}`$).

| Oracle | Statement | Class, tolerance |
|---|---|---|
| reference vectors | the 16 vectors above are committed as constants | exact |
| no overflow | built with `-ftrapv` or a runtime integer-overflow check on a debug build: no trap in $`10^8`$ draws | exact |
| uniformity | $`\chi^2`$ of the top byte over $`10^6`$ draws within $`255\pm3\sqrt{510}`$ (about $`\pm68`$) | statistical, fixed seed |
| counter hash avalanche | flipping one input bit flips each output bit with probability within $`0.5\pm0.02`$ over $`2^{16}`$ samples | statistical (decides the hash) |
| order independence | `do concurrent` noise equals the serial loop | exact |

## 2. Colour pipeline

**sRGB transfer** (IEC 61966-2-1): linear $`=c/12.92`$ for $`c\le0.04045`$, else $`((c+0.055)/1.055)^{2.4}`$; the inverse is $`12.92\,\ell`$ for $`\ell\le0.0031308`$, else $`1.055\ell^{1/2.4}-0.055`$.

**OKLab** (Ottosson, published 23 Dec 2020; **source**, read: the matrices below are those of the post as updated on 25 Jan 2021). Linear sRGB $`\to`$ LMS $`\to`$ cube root $`\to`$ Lab:

```math
\begin{pmatrix}l\\m\\s\end{pmatrix}=\sqrt[3]{\begin{pmatrix}0.4122214708&0.5363325363&0.0514459929\\0.2119034982&0.6806995451&0.1073969566\\0.0883024619&0.2817188376&0.6299787005\end{pmatrix}\begin{pmatrix}R\\G\\B\end{pmatrix}},\quad
\begin{pmatrix}L\\a\\b\end{pmatrix}=\begin{pmatrix}0.2104542553&0.7936177850&-0.0040720468\\1.9779984951&-2.4285922050&0.4505937099\\0.0259040371&0.7827717662&-0.8086757660\end{pmatrix}\begin{pmatrix}l\\m\\s\end{pmatrix}.
```

The inverse uses the published inverse matrices (in the check program) followed by cubing. $`C=\sqrt{a^2+b^2}`$, $`h=\operatorname{atan2}(b,a)`$. The matrices are given to ten decimals, so the round trip is exact only to about $`3\times10^{-7}`$: *checked* maximum round-trip error in linear RGB $`2.6\times10^{-7}`$ for white, red, green and blue; far below one 8-bit step ($`4\times10^{-3}`$).

**Cube root without a library.** $`y_0=\exp(\ln\lvert x\rvert/3)`$, then three Newton steps $`y\leftarrow y-(y^3-\lvert x\rvert)/(3y^2)`$, sign restored. *Checked*: maximum difference to `x**(1.0_wp/3.0_wp)` is $`1.1\times10^{-16}`$ on $`10^5`$ points of $`(0,1]`$, and $`\operatorname{cbrt}(-8)=-2`$ exactly. Used only when building the table, so cost is irrelevant.

**Phosphor ramps.** A ramp is $`L\in[0,1]`$ at fixed hue $`h_0`$ (green or amber) with chroma $`C(L)`$ as large as the sRGB gamut allows. **Gamut mapping:** for each $`L`$, bisect on $`C\in[0,C_{\max}]`$ at fixed $`(L,h_0)`$ for the largest $`C`$ whose linear RGB lies in $`[0,1]^3`$ (a sufficient test is `all(rgb >= 0 .and. rgb <= 1)` after conversion; 30 bisection steps give $`C`$ to $`10^{-9}`$). At fixed lightness and hue this is the hue-preserving, lightness-preserving clip (CSS Color 4 reaches for the same idea, then uses a JND-based clip to avoid chroma loss; **source**: CSS Color Module Level 4, gamut mapping, read).

**256-entry LUT.** Entry $`k\in[0,255]`$ stores the final bytes (decimal digits of $`R,G,B`$ in the escape sequence), precomputed once; the run-time cost per cell is an index and a copy. Quantizing the scalar $`x\in[0,1]`$: $`k=\operatorname{nint}(255\,\mathrm{clamp}(x))`$. **Quantization error:** the OKLab distance between adjacent entries must stay below one just noticeable difference, $`0.02`$ (**source**: CSS Color 4, "one JND is an OkLCh difference of 0.02"); with a ramp of total OKLab path length $`\Lambda`$ (lightness spans $`1`$ and chroma at most about $`0.3`$, so $`\Lambda\lesssim1.2`$), adjacent steps are about $`\Lambda/255\approx0.005`$, four times below a JND (**derived**; the smoothness oracle below measures it).

**Tone map.** Optical-thickness shading $`x=1-e^{-k\rho}`$ (Beer-Lambert), $`k`$ chosen so that the display range covers the field range; monotone, so the LUT ordering is preserved.

**Persistence.** $`P_{n+1}=\max(x_{n+1},\,\lambda P_n)`$ with $`\lambda=e^{-\Delta t_{\rm frame}/\tau_{\rm ph}}`$ gives a frame-rate-independent exponential afterglow with time constant $`\tau_{\rm ph}`$ (`--afterglow MS`, with `--decay` retained as a per-frame test knob). *Measured* on the 160x96 swirl demo (`hysteresis = 4, quant_step = 3`, 60 frames): `max(x, lambda * P)` is effectively inert on smooth content below `lambda ~ 0.99` per frame (at `lambda = 0.99`, bytes drop ~6.5 percent) and slightly increases bytes (+0.6 percent) on white noise because decaying cells cross quantization thresholds.

**Hysteresis deadband.** The renderer snaps quantized levels to multiples of `quant_step` (`s = 3` in the CLI) and compares the snapped level against the held previous level `prev_q`: values with `|raw_q - prev_q| <= K` keep `prev_q`. Consequently, static quantization error is up to `K`, released jumps are roughly `K + s`, and any `0 < K < s` behaves identically to `K = 0` (pinned by unit test).

**Oracles.**

| Test | Statement | Class, tolerance |
|---|---|---|
| round trip | linear RGB $`\to`$ OKLab $`\to`$ linear RGB for the 8 cube corners and $`10^4`$ random points | **R**: $`\le5\times10^{-7}`$ (*checked* $`2.6\times10^{-7}`$) |
| transfer | sRGB encode then decode on all 256 byte values returns the byte | exact |
| gamut | every LUT entry's linear RGB is in $`[0,1]`$ before rounding | exact |
| lightness | $`L`$ strictly increasing along the LUT | exact |
| smoothness | adjacent LUT entries within $`0.02`$ in OKLab | exact bound |
| hue | measured hue of every entry within $`1^\circ`$ of $`h_0`$ where $`C\gt 0.02`$ | **D**: bisection tolerance |

## 3. Half-block packing and the bytes budget

One character cell shows two vertically stacked pixels: `U+2580` (upper half block) with foreground = top pixel, background = bottom pixel; a $`160\times96`$ field becomes $`160`$ columns by $`48`$ rows (7680 cells), assuming the common terminal cell aspect of about $`1:2`$ so each half is roughly square.

**Worst case per cell**, truecolor with a combined sequence `ESC [ 38;2;R;G;B;48;2;R;G;B m` plus the 3-byte UTF-8 character `E2 96 80`: the parameter text `38;2;255;255;255;48;2;255;255;255` has $`33`$ characters, plus `ESC`, `[`, `m` is $`36`$, plus $`3`$ is $`\mathbf{39}`$ bytes (**derived**, counted). A full frame is $`39\times7680=299{,}520`$ bytes. The wave 1 target is $`\le40`$ KB per frame typical, i.e. an average of $`5.2`$ bytes per cell ($`40{,}000/7680`$; $`5.3`$ if a kilobyte is 1024 bytes): **at most about one cell in seven may be re-emitted at full cost**, so colour-run elision (omit a sequence when the cell's colours equal the previous cell's), frame differencing (skip unchanged cells with a cursor jump) and the flicker hysteresis are mandatory, not optimizations. Model, for a frame with $`N_c`$ changed cells in $`N_r`$ runs: bytes $`\approx N_r\cdot b_{\rm move}+N_c\cdot b_{\rm cell}`$ with $`b_{\rm move}\approx8`$ (`ESC[r;cH`) and $`b_{\rm cell}\le39`$; the benchmark prints the measured mean and 99th percentile and compares with this model.

**Encoding the character.** The three bytes of `U+2580` are written as `achar(226)//achar(150)//achar(128)`. Standard Fortran leaves characters above code 127 processor-dependent, so the renderer's self-test prints the bytes and compares them with `E2 96 80` on each compiler (gfortran, ifx, flang) before any frame is drawn, and falls back to a plain ASCII mode on mismatch.

**Oracles.**

| Test | Statement | Class, tolerance |
|---|---|---|
| worst case | the byte count of a maximal-entropy frame equals $`39N`$ bytes for $`N`$ cells exactly | exact |
| elision | a constant frame emits one sequence per row at most | exact |
| diff | an unchanged frame emits only the cursor move and synchronization sequences | exact |
| character | emitted bytes for the half block are `E2 96 80` | exact, per compiler |
| budget | typical frame from the noise demo at 30 frames per second: $`\le40`$ KB | **T** (the roadmap target) |

## 4. GPU

None of these kernels are offloaded: the renderer is output-bound on a serial byte stream. The random source and the LUT are the only parts that appear inside `do concurrent` (per-cell noise and index lookup); both are pure integer or table operations and are bit-identical on any device that implements 64-bit integers, which is a testable claim per compiler ([benchmark](benchmark.md)).
