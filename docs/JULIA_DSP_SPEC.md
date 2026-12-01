```markdown
# Task: Implement the DSP Engine for VCV Rack v2 Module `Julia`

Implement the complete C++ DSP engine, state management, patch serialization, and LED logic for the VCV Rack v2 module `Julia` (a 2-channel unquantized Julia fractal CV sequencer) inside `src/Julia.cpp` (and helper headers if needed).

## Strict Constraints
- **Do NOT create, modify, or replace the SVG panel or `JuliaWidget` component graphics/coordinates.** Preserve all existing widget placements and custom SVG component structs in `JuliaWidget`.
- If `ParamIds`, `InputIds`, `OutputIds`, or `LightIds` already exist in `src/Julia.cpp`, map the logic below to the existing enum identifiers; otherwise, define the enums specified in Section 1.
- All CV outputs are **raw, unquantized voltages** strictly bounded to `0.0V`–`+5.0V`. All gate and trigger outputs use standard VCV Rack levels (`0.0V` low, `+10.0V` high).
- **Audio-thread safety:** Never run heavy fractal iteration loops (`max_iter` up to `12000`) synchronously on the audio thread in `process()`. Offload 1D cross-section scanning and root solving to a background worker thread using lock-free/atomic double buffering, throttled to ~60 Hz on parameter dirty-flags.

---

## 1. Component Identifiers & Parameter Configuration

### Enums
```cpp
enum ParamIds {
    KNOB_LENGTH_GATE_PARAM,   // Primary: max_length (1..64) | Opt ON: gate (0.01..0.99)
    KNOB_X_RADIUS_PARAM,      // Primary: X (-1.5..1.5)      | Opt ON: radius (0.92..1.04)
    KNOB_ORDER_SHIFT_PARAM,   // SEQUENCER: order (0..6)     | LATCH: shift (-1.0..1.0)
    KNOB_Y_PARAM,             // Y / center_y (-1.5..1.5)
    KNOB_WIDTH_PARAM,         // width (0.1V..5.0V)
    KNOB_ZOOM_PARAM,          // zoom / span (0.002..3.0, exp 3)
    KNOB_SPEED_CLDIV_PARAM,   // Free: speed (60s..1s)       | Clocked: clock_divider (0..15)
    KNOB_RESOLUTION_PARAM,    // resolution / max_iter (100..12000, exp 2)
    KNOB_BASE_PARAM,          // base (0.0V..5.0V, 1V/Oct compatible)
    KNOB_ALPHA_PARAM,         // alpha_pos (0.0..1.0)
    KNOB_BETA_PARAM,          // beta_pos (0.0..1.0)
    KNOB_C_PARAM,             // c boundary phase (0.0..1.0)
    KNOB_TARGET_POS_PARAM,    // SEQUENCER: target (0.02..0.98) | LATCH: position (0.0..1.0)
    BUTTON_LATCH_PARAM,       // Toggle switch (0 = SEQUENCER, 1 = LATCH)
    BUTTON_INIT_PARAM,        // Momentary push-button (<3s fractal init, >=3s full init)
    BUTTON_OPT_PARAM,         // Toggle switch (0 = Primary, 1 = Opt secondary params)
    NUM_PARAMS
};

enum InputIds {
    JACK_BASE_INPUT,          // +/-5V added directly (1V/Oct accurate)
    JACK_ALPHA_INPUT,         // +/-5V scaled to +/-1.0
    JACK_BETA_INPUT,          // +/-5V scaled to +/-1.0
    JACK_C_INPUT,             // +/-5V scaled to +/-1.0 (wraps modulo 1.0)
    JACK_TARGET_POS_INPUT,    // +/-5V scaled to +/-1.0
    JACK_RESET_INPUT,         // Trigger input (>= 1.0V)
    JACK_CLOCK_IN_INPUT,      // External clock input (>= 1.0V)
    NUM_INPUTS
};

enum OutputIds {
    JACK_OUT_ALPHA_OUTPUT,    // Channel Alpha CV (0..5V)
    JACK_OUT_BETA_OUTPUT,     // Channel Beta CV (0..5V)
    JACK_GATE_ALPHA_OUTPUT,   // SEQUENCER: Gate Alpha (0/10V) | LATCH: Shifted Alpha CV (0..5V)
    JACK_GATE_BETA_OUTPUT,    // SEQUENCER: Gate Beta (0/10V)  | LATCH: Shifted Beta CV (0..5V)
    JACK_CLOCK_OUT_OUTPUT,    // Midpoint crossing trigger (0/10V, 1ms pulse)
    NUM_OUTPUTS
};

enum LightIds {
    ENUMS(LED_LENGTH_GATE_LIGHT, 3),
    ENUMS(LED_X_RADIUS_LIGHT, 3),
    ENUMS(LED_ORDER_SHIFT_LIGHT, 3),
    ENUMS(LED_Y_LIGHT, 3),
    ENUMS(LED_WIDTH_LIGHT, 3),
    ENUMS(LED_ZOOM_LIGHT, 3),
    ENUMS(LED_SPEED_CLDIV_LIGHT, 3),
    ENUMS(LED_RESOLUTION_LIGHT, 3),
    ENUMS(LED_LATCH_LIGHT, 3),
    ENUMS(LED_INIT_LIGHT, 3),
    ENUMS(LED_OPT_LIGHT, 3),
    ENUMS(LED_OUT_ALPHA_LIGHT, 3),
    ENUMS(LED_OUT_BETA_LIGHT, 3),
    ENUMS(LED_GATE_ALPHA_LIGHT, 3),
    ENUMS(LED_GATE_BETA_LIGHT, 3),
    ENUMS(LED_CLOCK_OUT_LIGHT, 3),
    NUM_LIGHTS
};

```

### Button Configuration

Configure `BUTTON_LATCH_PARAM` and `BUTTON_OPT_PARAM` as toggle switches and `BUTTON_INIT_PARAM` as a momentary push-button:

```cpp
configSwitch(BUTTON_LATCH_PARAM, 0.f, 1.f, 0.f, "Latch", {"Sequencer", "Latch"});
configSwitch(BUTTON_OPT_PARAM, 0.f, 1.f, 0.f, "Opt", {"Off", "On"});
configButton(BUTTON_INIT_PARAM, "Init");

```

Read states directly in `process()`:

```cpp
bool latchMode = params[BUTTON_LATCH_PARAM].getValue() > 0.5f;
bool optMode   = params[BUTTON_OPT_PARAM].getValue() > 0.5f;
bool initHeld  = params[BUTTON_INIT_PARAM].getValue() > 0.5f;

```

---

## 2. Internal State, Dual-Function Knobs & Patch Serialization

Configure dual-function knobs (`KNOB_LENGTH_GATE_PARAM`, `KNOB_X_RADIUS_PARAM`, `KNOB_ORDER_SHIFT_PARAM`, `KNOB_TARGET_POS_PARAM`) with normalized `[0.0f, 1.0f]` ranges. Store all logical parameters in dedicated member variables so switching `latchMode` or `optMode` never overwrites inactive parameters.

### Default Values & Categories

* **Fractal Calculation Category** (reset on short `< 3.0s` press of `BUTTON_INIT_PARAM`):
* `center_x = -0.745f` (Range: `[-1.5f, 1.5f]`, linear)
* `center_y = 0.115f` (Range: `[-1.5f, 1.5f]`, linear)
* `radius = 1.0f` (Range: `[0.92f, 1.04f]`, linear)
* `zoom_norm = 0.4886f` -> `span = 0.002f + std::pow(zoom_norm, 3.0f) * (3.0f - 0.002f)` (Default `span = 0.35f`, exponent `3`)
* `res_norm = 0.449f` -> `max_iter = (int)std::round(100.0f + std::pow(res_norm, 2.0f) * (12000.0f - 100.0f))` (Default `max_iter = 2500`, exponent `2`)
* `c_phase = 0.5f` (Range: `[0.0f, 1.0f]`, linear)


* **Sequencing & Quantising Categories** (reset ONLY on long `>= 3.0s` hold of `BUTTON_INIT_PARAM`):
* `max_length = 16` (Int range: `[1, 64]`)
* `gate_pct = 0.5f` (Range: `[0.01f, 0.99f]`)
* `order_mode = 0` (Int range: `[0, 6]`, default `0` = `up`)
* `shift_val = 0.25f` (Range: `[-1.0f, 1.0f]`)
* `width_val = 5.0f` (Range: `[0.1f, 5.0f]`)
* `speed_knob_norm = (60.0f - 10.0f) / 59.0f` (Range: `[0.0f, 1.0f]`, default `10.0s` free / index `8` = `1x` clocked)
* `base_val = 0.0f` (Range: `[0.0f, 5.0f]`)
* `alpha_pos = 0.5f` (Range: `[0.0f, 1.0f]`)
* `beta_pos = 0.5f` (Range: `[0.0f, 1.0f]`)
* `target_v = 0.5f` (Range: `[0.02f, 0.98f]`)
* `latch_pos = 0.5f` (Range: `[0.0f, 1.0f]`)



### Delta-Tracking for Dual-Function Knobs

Track `last_knob_pos` for each of the 4 dual-function knobs. On initialization, sync `last_knob_pos` to current knob values. Whenever `float delta = current_pos - last_knob_pos; std::abs(delta) > 1e-5f`:

1. **`KNOB_LENGTH_GATE_PARAM`**:
* `optMode == true`: `gate_pct = clamp(gate_pct + delta * 0.98f, 0.01f, 0.99f);`
* `optMode == false`: `max_length = clamp((int)std::round(1.0f + current_pos * 63.0f), 1, 64);`


2. **`KNOB_X_RADIUS_PARAM`**:
* `optMode == true`: `radius = clamp(radius + delta * (1.04f - 0.92f), 0.92f, 1.04f);`
* `optMode == false`: `center_x = clamp(center_x + delta * 3.0f, -1.5f, 1.5f);`


3. **`KNOB_ORDER_SHIFT_PARAM`**:
* `latchMode == true`: `shift_val = clamp(shift_val + delta * 2.0f, -1.0f, 1.0f);`
* `latchMode == false`: `order_mode = clamp((int)std::round(current_pos * 6.0f), 0, 6);`


4. **`KNOB_TARGET_POS_PARAM`**:
* `latchMode == true`: `latch_pos = clamp(latch_pos + delta, 0.0f, 1.0f);`
* `latchMode == false`: `target_v = clamp(target_v + delta * 0.96f, 0.02f, 0.98f);`



### JSON Serialization

Implement `dataToJson()` and `dataFromJson(json_t* rootJ)` to save and restore all secondary/internal state variables (`max_length`, `gate_pct`, `center_x`, `radius`, `order_mode`, `shift_val`, `target_v`, `latch_pos`).

### CV Modulation Inputs

* **`JACK_BASE_INPUT`** (1V/Oct accurate, direct voltage sum):
`eff_base = clamp(base_val + inputs[JACK_BASE_INPUT].getVoltage(), 0.0f, 5.0f);`
* **All other CV inputs** (`±5V` maps to `±1.0`, scale factor `0.2f`):
* `eff_alpha = clamp(alpha_pos + inputs[JACK_ALPHA_INPUT].getVoltage() * 0.2f, 0.0f, 1.0f);`
* `eff_beta = clamp(beta_pos + inputs[JACK_BETA_INPUT].getVoltage() * 0.2f, 0.0f, 1.0f);`
* `eff_c = eucMod(c_phase + inputs[JACK_C_INPUT].getVoltage() * 0.2f, 1.0f);`
* `eff_target = clamp(target_v + inputs[JACK_TARGET_POS_INPUT].getVoltage() * 0.2f, 0.02f, 0.98f);`
* `eff_latch_pos = clamp(latch_pos + inputs[JACK_TARGET_POS_INPUT].getVoltage() * 0.2f, 0.0f, 1.0f);`



---

## 3. Mathematical Engine (Worker Thread)

### 3.1 Mandelbrot Boundary Mapping for `c`

Compute $c = c_{\text{re}} + i c_{\text{im}}$ from `eff_c` $\in [0, 1)$ and `radius` $r \in [0.92, 1.04]$:

* If `eff_c < 0.75f` (Main Cardioid, $\theta = \frac{\text{eff\_c}}{0.75} \cdot 2\pi$):
* `c_re = r * (0.5 * std::cos(theta) - 0.25 * std::cos(2.0 * theta))`
* `c_im = r * (0.5 * std::sin(theta) - 0.25 * std::sin(2.0 * theta))`


* Else (Period-2 Bulb, $\theta = \frac{\text{eff\_c} - 0.75}{0.25} \cdot 2\pi$):
* `c_re = -1.0 + 0.25 * r * std::cos(theta)`
* `c_im = 0.25 * r * std::sin(theta)`



### 3.2 Continuous Potential Function $\nu(x_0, y_0)$

Use escape radius $R = 16.0$ (`ESCAPE_R2 = 256.0`, `LOG_ESCAPE = std::log(16.0)`, `INV_LN2 = 1.0 / M_LN2`):

```cpp
static inline double compute_v(double x0, double y0, double c_re, double c_im, int max_iter) {
    double x = x0, y = y0;
    double xx = x * x, yy = y * y;
    int n = 0;
    while ((xx + yy <= 256.0) && (n < max_iter)) {
        y = 2.0 * x * y + c_im;
        x = xx - yy + c_re;
        xx = x * x;
        yy = y * y;
        n++;
    }
    if (n >= max_iter) return (double)max_iter;
    double log_zn = 0.5 * std::log(xx + yy);
    double nu = (double)n + 1.0 - std::log(log_zn / LOG_ESCAPE) * INV_LN2;
    return nu < 0.0 ? 0.0 : nu;
}

```

### 3.3 1D Cross-Section Scan

1. Window bounds:
* `x_min = center_x - 0.5 * span`
* `y_min = center_y - 0.5 * span`
* `y_alpha = y_min + eff_alpha * span`
* `x_beta = x_min + eff_beta * span`


2. Sample `SCAN_RES = 1024` intervals (`1025` points, `step = span / 1024.0`):
* `alpha_samples[i] = compute_v(x_min + i * step, y_alpha, ...)`
* `beta_samples[i]  = compute_v(x_beta, y_min + i * step, ...)`


3. Track:
* Per-axis bounds: `[v_alpha_min, v_alpha_max]` and `[v_beta_min, v_beta_max]` (for LATCH normalization).
* Global bounds: `v_min = std::min(v_alpha_min, v_beta_min)` and `v_max = std::max(v_alpha_max, v_beta_max)` (for SEQUENCER target scaling).



### 3.4 Root Solving, Spatial Bin Centroid Folding & Normalization

1. `actual_target_v = v_min + eff_target * (v_max - v_min)`.
2. For `j = 0 .. SCAN_RES - 1`, detect crossings on `alpha_samples` and `beta_samples` where `(v0 <= actual_target_v && v1 >= actual_target_v) || (v0 >= actual_target_v && v1 <= actual_target_v)` and `v0 != v1`.
3. Refine each bracket using `BISECT_STEPS = 10` bisection iterations (`bisect_alpha` along $x$ at fixed $y_\alpha$; `bisect_beta` along $y$ at fixed $x_\beta$) to produce `raw_alpha` and `raw_beta`.
4. Fold `raw_alpha` and `raw_beta` to at most `max_length` steps using single-pass $O(N)$ **Spatial Bin Centroid Folding**:
* If `len <= max_length` or `len == 0`: return `roots` unchanged.
* If `max_length == 1`: return single element = arithmetic mean of all `roots`.
* Else: `r_min = roots.front()`, `r_max = roots.back()`, `range = r_max - r_min`. If `range <= 1e-12`, return `{r_min}`.
* `inv_bin = max_length / range`. Group consecutive roots sharing the same bin index `b = std::min(max_length - 1, (int)std::floor((r - r_min) * inv_bin))` and output the arithmetic mean of each non-empty bin.


5. Normalize coordinates and compute circular distances for each channel (shown for Alpha; repeat identically for Beta using `y_min`):
* `inv_span = 1.0 / span`, `n_scale = 0.5 + 0.5 * (actual_target_v / (double)max_iter)`.
* For each step `m = 0 .. N-1`:
`out_alpha_x[m] = clamp((folded_alpha[m] - x_min) * inv_span * n_scale, 0.0, 1.0);`
* Distances (Length $N$):
* If `N > 1`:
* For `m = 0 .. N-2`: `dist[m] = (folded_alpha[m + 1] - folded_alpha[m]) * inv_span;`
* Wrap-around duration: `total_span = (folded_alpha[N - 1] - folded_alpha[0]) * inv_span;`
* `dist[N - 1] = std::max(0.05, 1.0 - total_span);`
* **Sum-normalize `dist**`: divide every `dist[m]` by $\sum_{k=0}^{N-1} \text{dist}[k]$ so the total sum equals `1.0`.


* If `N == 1`: `dist[0] = 1.0`.
* If `N == 0`: empty sequence (handled safely in transport).





---

## 4. Mode 1: `SEQUENCER` Mode (`latchMode == false`)

Run two independent channel state machines (Channel Alpha and Channel Beta). If a channel's active sequence length `N == 0`, hold its last CV output (or `eff_base`) and output `0.0V` on its gate. Whenever `N` changes dynamically, clamp the active step index into `[0, N - 1]`.

### 4.1 Playback Order (`order_mode`)

For sequence length `N` (if `N == 1`, always stay on index `0`):

* `0` (`up`): `0 -> 1 -> ... -> N-1 -> 0`
* `1` (`down`): `N-1 -> N-2 -> ... -> 0 -> N-1`
* `2` (`updown`, exclusive turnaround): `0 -> 1 -> ... -> N-1 -> N-2 -> ... -> 1 -> 0` (endpoints NOT repeated)
* `3` (`downup`, exclusive turnaround): `N-1 -> N-2 -> ... -> 0 -> 1 -> ... -> N-2 -> N-1` (endpoints NOT repeated)
* `4` (`up&down`, inclusive turnaround): `0 -> 1 -> ... -> N-1 -> N-1 -> N-2 -> ... -> 0 -> 0` (endpoints repeated at turnaround)
* `5` (`down&up`, inclusive turnaround): `N-1 -> N-2 -> ... -> 0 -> 0 -> 1 -> ... -> N-1 -> N-1` (endpoints repeated at turnaround)
* `6` (`random`): uniform random integer in `[0, N-1]` on each step advance.

### 4.2 Clock Detection & Timing

Active external clock is `true` iff `inputs[JACK_CLOCK_IN_INPUT].isConnected()` AND a rising edge (`>= 1.0V` via `dsp::SchmittTrigger`) was received within the last `2.0f` seconds.

#### A. Free-Running Mode (No active external clock)

* Total loop duration from `KNOB_SPEED_CLDIV_PARAM` (`speed_knob_norm` $\in [0.0, 1.0]$):
`T_loop = 60.0f - speed_knob_norm * 59.0f;` (`60.0s` CCW to `1.0s` CW).
* Duration of current step `k`: `D[k] = std::max(0.005f, dist[k] * T_loop);` (5 ms floor prevents lockups).
* Advance `step_timer += args.sampleTime`. When `step_timer >= D[k]`, subtract `D[k]` and advance to the next step according to `order_mode`.
* Gate output (`JACK_GATE_ALPHA_OUTPUT` / `JACK_GATE_BETA_OUTPUT`): `+10.0V` while `step_timer < gate_pct * D[k]`, else `0.0V`.

#### B. Clocked Mode (Active external clock)

* Measure incoming clock period `T_clk` between consecutive rising edges on `JACK_CLOCK_IN_INPUT`.
* Map `KNOB_SPEED_CLDIV_PARAM` (`0.0` CCW to `1.0` CW) to index `0..15` of:
```cpp
static constexpr float CLOCK_RATIOS[16] = {
    1.f/16.f, 3.f/32.f, 1.f/8.f, 3.f/16.f, 1.f/4.f, 3.f/8.f, 1.f/2.f, 3.f/4.f,
    1.f, 1.5f, 2.f, 3.f, 4.f, 6.f, 8.f, 12.f
};

```


* Divided/multiplied tick period: `T_div = T_clk / CLOCK_RATIOS[div_idx]`.
* Total loop duration: `T_loop = T_div * N` (where `N` is the channel's active step count).
* **Fractal Rhythm Quantization to Divided Clock**:
Quantize the normalized `dist[0..N-1]` array into integer tick counts `Q[0..N-1]` summing to `N` using cumulative rounding (Bresenham):
* Compute cumulative ideal ticks `cum_ideal[k] = sum_{i=0}^{k-1} (dist[i] * N)`.
* Assign step `k` tick count `Q[k] = std::max(1, (int)std::round(cum_ideal[k+1]) - (int)std::round(cum_ideal[k]))`, adjusting the final step if needed so the pattern locks cleanly to divided clock edges.
* Drive a divided clock phase accumulator synchronized to incoming `JACK_CLOCK_IN_INPUT` edges; advance each step after `Q[k]` divided ticks have elapsed.


* Gate output: step `k` lasts `D[k] = Q[k] * T_div` seconds. Output `+10.0V` for `gate_pct * D[k]` seconds from step start, else `0.0V`.

---

## 5. Mode 2: `LATCH` Mode (`latchMode == true`)

When `latchMode == true`, freeze both sequencer transports. All 4 channel outputs become continuous potential ($\nu$) CV probes:

1. Primary normalized coordinate: `p1 = eff_latch_pos` $\in [0.0, 1.0]$.
2. Shifted normalized coordinate with edge-bounce reflection:
```cpp
static inline float bounce01(float u) {
    float m = std::fmod(u, 2.0f);
    if (m < 0.0f) m += 2.0f;
    return m <= 1.0f ? m : 2.0f - m;
}
float p2 = bounce01(p1 + shift_val);

```


3. Evaluate $\nu$ (either by interpolating the latest 1025-point 1D scan buffer or evaluating `compute_v` directly on the worker thread—using linear interpolation on `alpha_samples`/`beta_samples` guarantees zero audio-thread latency):
* `v_out_alpha  = sample_axis(alpha_samples, p1)`
* `v_gate_alpha = sample_axis(alpha_samples, p2)`
* `v_out_beta   = sample_axis(beta_samples, p1)`
* `v_gate_beta  = sample_axis(beta_samples, p2)`


4. Normalize against each axis's local cross-section bounds:
* `u_out_alpha  = clamp((v_out_alpha  - v_alpha_min) / std::max(1e-6, v_alpha_max - v_alpha_min), 0.0, 1.0)`
* `u_gate_alpha = clamp((v_gate_alpha - v_alpha_min) / std::max(1e-6, v_alpha_max - v_alpha_min), 0.0, 1.0)`
* `u_out_beta   = clamp((v_out_beta   - v_beta_min)  / std::max(1e-6, v_beta_max  - v_beta_min),  0.0, 1.0)`
* `u_gate_beta  = clamp((v_gate_beta  - v_beta_min)  / std::max(1e-6, v_beta_max  - v_beta_min),  0.0, 1.0)`


5. Scale all 4 values (`u_out_alpha`, `u_out_beta`, `u_gate_alpha`, `u_gate_beta`) through the CV output stage below and write to `JACK_OUT_ALPHA_OUTPUT`, `JACK_OUT_BETA_OUTPUT`, `JACK_GATE_ALPHA_OUTPUT`, and `JACK_GATE_BETA_OUTPUT`.

---

## 6. Output Scaling, `clock out`, Reset & Init

### 6.1 Output Voltage Scaling (`base` & `width`)

For every normalized CV output $u \in [0.0, 1.0]$:

```cpp
float V_out = clamp(eff_base + u * width_val, 0.0f, 5.0f);

```

Range is `[eff_base, min(5.0V, eff_base + width_val)]`.

### 6.2 `JACK_CLOCK_OUT_OUTPUT`

Trigger a `1 ms` `+10.0V` pulse (`dsp::PulseGenerator`) whenever the active normalized value (`u_out_alpha` or `u_out_beta` in SEQUENCER mode; `u_out_alpha` or `u_out_beta` in LATCH mode) crosses `0.5f` in either direction:
`(prev < 0.5f && curr >= 0.5f) || (prev > 0.5f && curr <= 0.5f)`.

### 6.3 `JACK_RESET_INPUT`

On rising edge (`dsp::SchmittTrigger` at `1.0V`), reset both Alpha and Beta step indices, ping-pong directions, divided clock counters, and step timers to the first step of the current `order_mode` (`0` for `up`/`updown`/`up&down`/`random`; `N-1` for `down`/`downup`/`down&up`).

### 6.4 `BUTTON_INIT_PARAM`

Track `init_hold_time` and `init_long_triggered` while `initHeld == true`:

* **Long hold (`init_hold_time >= 3.0f` and `!init_long_triggered`)**: Immediately reset **ALL** parameters (Fractal Calculation + Sequencing + Quantising + toggle states) to their defaults, sync physical knob `params[...].setValue(...)` to match, set `init_long_triggered = true`, and trigger a `0.15s` white flash on `LED_INIT_LIGHT`.
* **Short press release (`!initHeld` when `init_hold_time > 0.0f` and `!init_long_triggered`)**: Reset **ONLY** the Fractal Calculation category (`center_x`, `center_y`, `radius`, `zoom_norm`, `res_norm`, `c_phase`) to their defaults, sync their physical knob values, and trigger a `0.15s` white flash on `LED_INIT_LIGHT`.
* Reset `init_hold_time = 0.0f` and `init_long_triggered = false` on release.

---

## 7. RGB LED Logic

All LEDs use `ENUMS(LED_NAME, 3)` with offsets `+0` (Red), `+1` (Green), `+2` (Blue). Update lights using `setBrightness()` (or `setSmoothBrightness(val, args.sampleTime)` for smooth fades).

### 7.1 Parameter LEDs (8 Left-Column LEDs)

For each of the 8 left-column LEDs, compute the normalized `[0.0f, 1.0f]` value `t` of the **currently active** parameter assigned to that knob (e.g., `gate_pct` when `optMode == true` on `LED_LENGTH_GATE_LIGHT`; `radius` when `optMode == true` on `LED_X_RADIUS_LIGHT`; `shift_val` when `latchMode == true` on `LED_ORDER_SHIFT_LIGHT`):

* **`latchMode == false` (SEQUENCER)**: Yellow `(1.0, 1.0, 0.0)` at `t = 0` to Red `(1.0, 0.0, 0.0)` at `t = 1`:
`R = 1.0f; G = 1.0f - t; B = 0.0f;`
* **`latchMode == true` (LATCH)**: Blue `(0.0, 0.0, 1.0)` at `t = 0` to Magenta `(1.0, 0.0, 1.0)` at `t = 1`:
`R = t; G = 0.0f; B = 1.0f;`

### 7.2 Button LEDs

* **`LED_LATCH_LIGHT`**: Off `(0, 0, 0)` in SEQUENCER mode; Magenta `(1.0f, 0.0f, 1.0f)` in LATCH mode.
* **`LED_OPT_LIGHT`**: Off `(0, 0, 0)` when `optMode == false`; Yellow `(1.0f, 1.0f, 0.0f)` in SEQUENCER mode or Magenta `(1.0f, 0.0f, 1.0f)` in LATCH mode when `optMode == true`.
* **`LED_INIT_LIGHT`**: Off when idle; fades Yellow `(1, 1, 0)` -> Red `(1, 0, 0)` over `init_hold_time / 3.0f` while held; flashes White `(1, 1, 1)` for `0.15s` upon executing either reset.

### 7.3 Output LEDs (Fixed Color, Brightness-Only Fade)

* **`LED_OUT_ALPHA_LIGHT`**: Fixed **Green** `(0.0f, b, 0.0f)` where `b = clamp(V_out_alpha / 5.0f, 0.0f, 1.0f)`.
* **`LED_OUT_BETA_LIGHT`**: Fixed **Cyan** `(0.0f, b, b)` where `b = clamp(V_out_beta / 5.0f, 0.0f, 1.0f)`.
* **`LED_GATE_ALPHA_LIGHT`**: Fixed **Green** `(0.0f, b, 0.0f)` where `b = latchMode ? clamp(V_gate_alpha / 5.0f, 0.0f, 1.0f) : clamp(V_gate_alpha / 10.0f, 0.0f, 1.0f)`.
* **`LED_GATE_BETA_LIGHT`**: Fixed **Cyan** `(0.0f, b, b)` where `b = latchMode ? clamp(V_gate_beta / 5.0f, 0.0f, 1.0f) : clamp(V_gate_beta / 10.0f, 0.0f, 1.0f)`.
* **`LED_CLOCK_OUT_LIGHT`**: Fixed **White** `(b, b, b)` driven by a `50 ms` visual decay envelope triggered by `JACK_CLOCK_OUT_OUTPUT` pulses.

```

*(Note: `BUTTON_LATCH_PARAM` and `BUTTON_OPT_PARAM` are updated here to `configSwitch` toggles to match your current `JuliaWidget` setup, and `dataToJson`/`dataFromJson` serialization plus worker-thread double buffering have been added so dual-function knob states save in patches and high `resolution` values do not stall Rack's audio thread[cite: 2, 4, 5, 7].)*

```