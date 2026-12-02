#include "plugin.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <mutex>
#include <thread>
#include <vector>


namespace {

static constexpr int SCAN_RES = 1024;
static constexpr int MAX_SEQ_STEPS = 64;
static constexpr int BISECT_STEPS = 10;

static constexpr float DEFAULT_CENTER_X = -0.745f;
static constexpr float DEFAULT_CENTER_Y = 0.115f;
static constexpr float DEFAULT_RADIUS = 1.0f;
static constexpr float DEFAULT_SPAN = 0.35f;
static constexpr int DEFAULT_MAX_ITER = 2500;
static constexpr float DEFAULT_C_PHASE = 0.5f;

static constexpr int DEFAULT_MAX_LENGTH = 16;
static constexpr float DEFAULT_GATE_PCT = 0.5f;
static constexpr int DEFAULT_ORDER_MODE = 0;
static constexpr float DEFAULT_SHIFT_VAL = 0.25f;
static constexpr float DEFAULT_WIDTH_VAL = 5.0f;
static constexpr float DEFAULT_SPEED_SEC = 10.0f;
static constexpr int DEFAULT_CLOCK_DIV_IDX = 8;
static constexpr float DEFAULT_BASE_VAL = 0.0f;
static constexpr float DEFAULT_ALPHA_POS = 0.5f;
static constexpr float DEFAULT_BETA_POS = 0.5f;
static constexpr float DEFAULT_TARGET_V = 0.5f;
static constexpr float DEFAULT_LATCH_POS = 0.5f;

static constexpr float CLOCK_RATIOS[16] = {
	1.f / 16.f, 3.f / 32.f, 1.f / 8.f, 3.f / 16.f,
	1.f / 4.f,  3.f / 8.f,  1.f / 2.f, 3.f / 4.f,
	1.f,        1.5f,       2.f,       3.f,
	4.f,        6.f,        8.f,       12.f
};

static const char* const CLOCK_DIV_LABELS[16] = {
	"1/16", "3/32", "1/8", "3/16", "1/4", "3/8", "1/2", "3/4",
	"1", "3/2", "2/1", "3/1", "4/1", "6/1", "8/1", "12/1"
};

static const char* const ORDER_LABELS[7] = {
	"up", "down", "updown", "downup", "up&down", "down&up", "random"
};

static inline double clampDouble(double x, double a, double b) {
	return x < a ? a : (x > b ? b : x);
}

static inline float spanToZoomNorm(float span) {
	float norm3 = rack::math::clamp((span - 0.002f) / (3.0f - 0.002f), 0.0f, 1.0f);
	return std::cbrt(norm3);
}

static inline float zoomNormToSpan(float zoomNorm) {
	float z = rack::math::clamp(zoomNorm, 0.0f, 1.0f);
	return 0.002f + std::pow(z, 3.0f) * (3.0f - 0.002f);
}

static inline float maxIterToResNorm(int maxIter) {
	float norm2 = rack::math::clamp(((float)maxIter - 100.0f) / (12000.0f - 100.0f), 0.0f, 1.0f);
	return std::sqrt(norm2);
}

static inline int resNormToMaxIter(float resNorm) {
	float r = rack::math::clamp(resNorm, 0.0f, 1.0f);
	return rack::math::clamp((int)std::round(100.0f + std::pow(r, 2.0f) * (12000.0f - 100.0f)), 100, 12000);
}

static inline float bounce01(float u) {
	float m = std::fmod(u, 2.0f);
	if (m < 0.0f) {
		m += 2.0f;
	}
	return m <= 1.0f ? m : 2.0f - m;
}

static inline double compute_v(double x0, double y0, double c_re, double c_im, int max_iter) {
	static const double LOG_ESCAPE = std::log(16.0);
	static const double INV_LN2 = 1.0 / M_LN2;

	double x = x0;
	double y = y0;
	double xx = x * x;
	double yy = y * y;
	int n = 0;
	while ((xx + yy <= 256.0) && (n < max_iter)) {
		y = 2.0 * x * y + c_im;
		x = xx - yy + c_re;
		xx = x * x;
		yy = y * y;
		n++;
	}
	if (n >= max_iter) {
		return (double)max_iter;
	}
	double mag2 = xx + yy;
	if (mag2 <= 1.0000001) {
		return 0.0;
	}
	double log_zn = 0.5 * std::log(mag2);
	if (log_zn <= 1e-12) {
		return 0.0;
	}
	double nu = (double)n + 1.0 - std::log(log_zn / LOG_ESCAPE) * INV_LN2;
	return nu < 0.0 ? 0.0 : nu;
}

static inline double bisect_alpha(double a, double b, double fa, double y_alpha, double target, double c_re, double c_im, int max_iter) {
	for (int iter = 0; iter < BISECT_STEPS; ++iter) {
		double mid = 0.5 * (a + b);
		double fmid = compute_v(mid, y_alpha, c_re, c_im, max_iter) - target;
		if ((fa <= 0.0 && fmid <= 0.0) || (fa >= 0.0 && fmid >= 0.0)) {
			a = mid;
			fa = fmid;
		}
		else {
			b = mid;
		}
	}
	return 0.5 * (a + b);
}

static inline double bisect_beta(double a, double b, double fa, double x_beta, double target, double c_re, double c_im, int max_iter) {
	for (int iter = 0; iter < BISECT_STEPS; ++iter) {
		double mid = 0.5 * (a + b);
		double fmid = compute_v(x_beta, mid, c_re, c_im, max_iter) - target;
		if ((fa <= 0.0 && fmid <= 0.0) || (fa >= 0.0 && fmid >= 0.0)) {
			a = mid;
			fa = fmid;
		}
		else {
			b = mid;
		}
	}
	return 0.5 * (a + b);
}

static void fold_roots(const std::vector<double>& roots, int max_length, std::vector<double>& out) {
	out.clear();
	int len = (int)roots.size();
	if (len == 0 || max_length <= 0) {
		return;
	}
	if (len <= max_length) {
		out = roots;
		return;
	}
	if (max_length == 1) {
		double sum = 0.0;
		for (double r : roots) {
			sum += r;
		}
		out.push_back(sum / (double)len);
		return;
	}
	double r_min = roots.front();
	double r_max = roots.back();
	double range = r_max - r_min;
	if (range <= 1e-12) {
		out.push_back(r_min);
		return;
	}

	double inv_bin = (double)max_length / range;
	int cur_bin = -1;
	double bin_sum = 0.0;
	int bin_count = 0;

	for (int i = 0; i < len; ++i) {
		double r = roots[i];
		int b = std::min(max_length - 1, std::max(0, (int)std::floor((r - r_min) * inv_bin)));
		if (b != cur_bin) {
			if (bin_count > 0) {
				out.push_back(bin_sum / (double)bin_count);
			}
			cur_bin = b;
			bin_sum = r;
			bin_count = 1;
		}
		else {
			bin_sum += r;
			bin_count++;
		}
	}
	if (bin_count > 0) {
		out.push_back(bin_sum / (double)bin_count);
	}
}

static inline double sample_axis(const double* samples, float p) {
	double pos = clampDouble((double)p, 0.0, 1.0) * (double)SCAN_RES;
	int idx = (int)std::floor(pos);
	if (idx >= SCAN_RES) {
		return samples[SCAN_RES];
	}
	if (idx < 0) {
		return samples[0];
	}
	double frac = pos - (double)idx;
	return samples[idx] * (1.0 - frac) + samples[idx + 1] * frac;
}

struct WorkerParams {
	float center_x = DEFAULT_CENTER_X;
	float center_y = DEFAULT_CENTER_Y;
	float radius = DEFAULT_RADIUS;
	float span = DEFAULT_SPAN;
	int max_iter = DEFAULT_MAX_ITER;
	float eff_c = DEFAULT_C_PHASE;
	float eff_alpha = DEFAULT_ALPHA_POS;
	float eff_beta = DEFAULT_BETA_POS;
	float eff_target = DEFAULT_TARGET_V;
	int max_length = DEFAULT_MAX_LENGTH;

	bool approxEquals(const WorkerParams& o) const {
		return max_iter == o.max_iter &&
		       max_length == o.max_length &&
		       std::abs(center_x - o.center_x) <= 1e-6f &&
		       std::abs(center_y - o.center_y) <= 1e-6f &&
		       std::abs(radius - o.radius) <= 1e-6f &&
		       std::abs(span - o.span) <= 1e-7f &&
		       std::abs(eff_c - o.eff_c) <= 1e-6f &&
		       std::abs(eff_alpha - o.eff_alpha) <= 1e-6f &&
		       std::abs(eff_beta - o.eff_beta) <= 1e-6f &&
		       std::abs(eff_target - o.eff_target) <= 1e-6f;
	}
};

struct FractalSnapshot {
	double alpha_samples[SCAN_RES + 1] = {};
	double beta_samples[SCAN_RES + 1] = {};
	double v_alpha_min = 0.0;
	double v_alpha_max = 1.0;
	double v_beta_min = 0.0;
	double v_beta_max = 1.0;
	double v_min = 0.0;
	double v_max = 1.0;

	int alpha_len = 0;
	float out_alpha_x[MAX_SEQ_STEPS] = {};
	float alpha_dist[MAX_SEQ_STEPS] = {};

	int beta_len = 0;
	float out_beta_y[MAX_SEQ_STEPS] = {};
	float beta_dist[MAX_SEQ_STEPS] = {};
};

static void evaluateFractalSnapshot(
	const WorkerParams& wp,
	FractalSnapshot& snap,
	std::vector<double>& raw_alpha,
	std::vector<double>& raw_beta,
	std::vector<double>& folded_alpha,
	std::vector<double>& folded_beta
) {
	// 3.1 Mandelbrot Boundary Mapping for c
	double eff_c = (double)wp.eff_c;
	if (eff_c >= 1.0 || eff_c < 0.0) {
		eff_c = 0.0;
	}
	double r = (double)wp.radius;
	double c_re = 0.0;
	double c_im = 0.0;
	if (eff_c < 0.75) {
		double theta = (eff_c / 0.75) * (2.0 * M_PI);
		c_re = r * (0.5 * std::cos(theta) - 0.25 * std::cos(2.0 * theta));
		c_im = r * (0.5 * std::sin(theta) - 0.25 * std::sin(2.0 * theta));
	}
	else {
		double theta = ((eff_c - 0.75) / 0.25) * (2.0 * M_PI);
		c_re = -1.0 + 0.25 * r * std::cos(theta);
		c_im = 0.25 * r * std::sin(theta);
	}

	// 3.3 1D Cross-Section Scan
	double span = std::max(0.002, (double)wp.span);
	double x_min = (double)wp.center_x - 0.5 * span;
	double y_min = (double)wp.center_y - 0.5 * span;
	double y_alpha = y_min + (double)wp.eff_alpha * span;
	double x_beta = x_min + (double)wp.eff_beta * span;
	double step = span / (double)SCAN_RES;
	int max_iter = std::max(100, wp.max_iter);

	double va0 = compute_v(x_min, y_alpha, c_re, c_im, max_iter);
	double vb0 = compute_v(x_beta, y_min, c_re, c_im, max_iter);
	snap.alpha_samples[0] = va0;
	snap.beta_samples[0] = vb0;

	double v_alpha_min = va0;
	double v_alpha_max = va0;
	double v_beta_min = vb0;
	double v_beta_max = vb0;

	for (int i = 1; i <= SCAN_RES; ++i) {
		double va = compute_v(x_min + (double)i * step, y_alpha, c_re, c_im, max_iter);
		double vb = compute_v(x_beta, y_min + (double)i * step, c_re, c_im, max_iter);
		snap.alpha_samples[i] = va;
		snap.beta_samples[i] = vb;
		if (va < v_alpha_min) v_alpha_min = va;
		if (va > v_alpha_max) v_alpha_max = va;
		if (vb < v_beta_min) v_beta_min = vb;
		if (vb > v_beta_max) v_beta_max = vb;
	}

	snap.v_alpha_min = v_alpha_min;
	snap.v_alpha_max = v_alpha_max;
	snap.v_beta_min = v_beta_min;
	snap.v_beta_max = v_beta_max;
	snap.v_min = std::min(v_alpha_min, v_beta_min);
	snap.v_max = std::max(v_alpha_max, v_beta_max);

	// 3.4 Root Solving, Spatial Bin Centroid Folding & Normalization
	double actual_target_v = snap.v_min + (double)wp.eff_target * (snap.v_max - snap.v_min);
	double dedup_eps = 1e-9 * span;

	raw_alpha.clear();
	raw_beta.clear();

	for (int j = 0; j < SCAN_RES; ++j) {
		double v0 = snap.alpha_samples[j];
		double v1 = snap.alpha_samples[j + 1];
		if (v0 != v1 && ((v0 <= actual_target_v && v1 >= actual_target_v) || (v0 >= actual_target_v && v1 <= actual_target_v))) {
			double a = x_min + (double)j * step;
			double b = a + step;
			double root = 0.0;
			if (v0 == actual_target_v) {
				root = a;
			}
			else if (v1 == actual_target_v) {
				root = b;
			}
			else {
				root = bisect_alpha(a, b, v0 - actual_target_v, y_alpha, actual_target_v, c_re, c_im, max_iter);
			}
			if (raw_alpha.empty() || std::abs(root - raw_alpha.back()) > dedup_eps) {
				raw_alpha.push_back(root);
			}
		}

		double b0 = snap.beta_samples[j];
		double b1 = snap.beta_samples[j + 1];
		if (b0 != b1 && ((b0 <= actual_target_v && b1 >= actual_target_v) || (b0 >= actual_target_v && b1 <= actual_target_v))) {
			double a = y_min + (double)j * step;
			double b = a + step;
			double root = 0.0;
			if (b0 == actual_target_v) {
				root = a;
			}
			else if (b1 == actual_target_v) {
				root = b;
			}
			else {
				root = bisect_beta(a, b, b0 - actual_target_v, x_beta, actual_target_v, c_re, c_im, max_iter);
			}
			if (raw_beta.empty() || std::abs(root - raw_beta.back()) > dedup_eps) {
				raw_beta.push_back(root);
			}
		}
	}

	int max_len = rack::math::clamp(wp.max_length, 1, MAX_SEQ_STEPS);
	fold_roots(raw_alpha, max_len, folded_alpha);
	fold_roots(raw_beta, max_len, folded_beta);

	double inv_span = 1.0 / span;
	double n_scale = 0.5 + 0.5 * (actual_target_v / (double)max_iter);

	// Normalize Alpha
	int na = std::min((int)folded_alpha.size(), MAX_SEQ_STEPS);
	snap.alpha_len = na;
	for (int m = 0; m < na; ++m) {
		double norm_x = clampDouble((folded_alpha[m] - x_min) * inv_span * n_scale, 0.0, 1.0);
		snap.out_alpha_x[m] = (float)norm_x;
	}
	if (na > 1) {
		double sum_dist = 0.0;
		for (int m = 0; m < na - 1; ++m) {
			double d = std::max(0.0, (folded_alpha[m + 1] - folded_alpha[m]) * inv_span);
			snap.alpha_dist[m] = (float)d;
			sum_dist += d;
		}
		double total_span = (folded_alpha[na - 1] - folded_alpha[0]) * inv_span;
		double wrap_d = std::max(0.05, 1.0 - total_span);
		snap.alpha_dist[na - 1] = (float)wrap_d;
		sum_dist += wrap_d;
		if (sum_dist > 1e-12) {
			float inv_sum = (float)(1.0 / sum_dist);
			for (int m = 0; m < na; ++m) {
				snap.alpha_dist[m] *= inv_sum;
			}
		}
		else {
			float unif = 1.0f / (float)na;
			for (int m = 0; m < na; ++m) {
				snap.alpha_dist[m] = unif;
			}
		}
	}
	else if (na == 1) {
		snap.alpha_dist[0] = 1.0f;
	}

	// Normalize Beta
	int nb = std::min((int)folded_beta.size(), MAX_SEQ_STEPS);
	snap.beta_len = nb;
	for (int m = 0; m < nb; ++m) {
		double norm_y = clampDouble((folded_beta[m] - y_min) * inv_span * n_scale, 0.0, 1.0);
		snap.out_beta_y[m] = (float)norm_y;
	}
	if (nb > 1) {
		double sum_dist = 0.0;
		for (int m = 0; m < nb - 1; ++m) {
			double d = std::max(0.0, (folded_beta[m + 1] - folded_beta[m]) * inv_span);
			snap.beta_dist[m] = (float)d;
			sum_dist += d;
		}
		double total_span = (folded_beta[nb - 1] - folded_beta[0]) * inv_span;
		double wrap_d = std::max(0.05, 1.0 - total_span);
		snap.beta_dist[nb - 1] = (float)wrap_d;
		sum_dist += wrap_d;
		if (sum_dist > 1e-12) {
			float inv_sum = (float)(1.0 / sum_dist);
			for (int m = 0; m < nb; ++m) {
				snap.beta_dist[m] *= inv_sum;
			}
		}
		else {
			float unif = 1.0f / (float)nb;
			for (int m = 0; m < nb; ++m) {
				snap.beta_dist[m] = unif;
			}
		}
	}
	else if (nb == 1) {
		snap.beta_dist[0] = 1.0f;
	}
}

struct ChannelSequencer {
	int step_idx = 0;
	int dir = 1;
	float step_timer = 0.0f;
	float step_elapsed_time = 0.0f;
	int ticks_in_step = 0;
	float held_u = 0.0f;
	bool has_played = false;

	void resetToStart(int N, int order_mode) {
		if (order_mode == 1 || order_mode == 3 || order_mode == 5) {
			step_idx = (N > 0) ? (N - 1) : 0;
			dir = -1;
		}
		else {
			step_idx = 0;
			dir = 1;
		}
		step_timer = 0.0f;
		step_elapsed_time = 0.0f;
		ticks_in_step = 0;
	}

	void advanceStep(int N, int order_mode) {
		if (N <= 1) {
			step_idx = 0;
			return;
		}
		step_idx = rack::math::clamp(step_idx, 0, N - 1);
		switch (order_mode) {
			case 0: // up
				dir = 1;
				step_idx = (step_idx + 1) % N;
				break;
			case 1: // down
				dir = -1;
				step_idx = (step_idx - 1 + N) % N;
				break;
			case 2: // updown (exclusive turnaround)
			case 3: // downup (exclusive turnaround)
				if (dir >= 0) {
					if (step_idx >= N - 1) {
						dir = -1;
						step_idx = N - 2;
					}
					else {
						step_idx++;
					}
				}
				else {
					if (step_idx <= 0) {
						dir = 1;
						step_idx = 1;
					}
					else {
						step_idx--;
					}
				}
				break;
			case 4: // up&down (inclusive turnaround)
			case 5: // down&up (inclusive turnaround)
				if (dir >= 0) {
					if (step_idx >= N - 1) {
						dir = -1;
					}
					else {
						step_idx++;
					}
				}
				else {
					if (step_idx <= 0) {
						dir = 1;
					}
					else {
						step_idx--;
					}
				}
				break;
			case 6: // random
			default:
				step_idx = rack::math::clamp((int)std::floor(rack::random::uniform() * (float)N), 0, N - 1);
				break;
		}
	}
};

static inline void computeQuantizedTicks(const float* dist, int N, int* Q) {
	if (N <= 0) {
		return;
	}
	if (N == 1) {
		Q[0] = 1;
		return;
	}
	float cum = 0.0f;
	int prev_round = 0;
	for (int k = 0; k < N; ++k) {
		cum += dist[k] * (float)N;
		int next_round = (k == N - 1) ? N : (int)std::round(cum);
		Q[k] = std::max(1, next_round - prev_round);
		prev_round = next_round;
	}
}

} // namespace


struct Julia : Module {
	enum ParamId {
		BUTTON_LATCH_PARAM,
		BUTTON_INIT_PARAM,
		KNOB_LENGTH_GATE_PARAM,
		KNOB_BASE_PARAM,
		KNOB_X_RADIUS_PARAM,
		KNOB_ORDER_SHIFT_PARAM,
		KNOB_Α_PARAM,
		KNOB_Y_PARAM,
		KNOB_Β_PARAM,
		KNOB_WIDTH_PARAM,
		KNOB_ZOOM_PARAM,
		KNOB_C_PARAM,
		KNOB_SPEED_CLDIV_PARAM,
		KNOB_RESOLUTION_PARAM,
		KNOB_TARGET_POS_PARAM,
		BUTTON_OPT_PARAM,
		PARAMS_LEN
	};
	enum InputId {
		INPUT_BASE_INPUT,
		INPUT_Α_INPUT,
		INPUT_Β_INPUT,
		INPUT_C_INPUT,
		INPUT_RESET_INPUT,
		INPUT_TARGET_POSITION_INPUT,
		INPUT_CLOCK_INPUT,
		INPUTS_LEN
	};
	enum OutputId {
		OUTPUT_OUTΑ_OUTPUT,
		OUTPUT_OUTΒ_OUTPUT,
		OUTPUT_GATEΑ_OUTPUT,
		OUTPUT_GATEΒ_OUTPUT,
		OUTPUT_CLOCK_OUT_OUTPUT,
		OUTPUTS_LEN
	};
	enum LightId {
		ENUMS(LED_MAX_LENGTH_LIGHT, 3),
		ENUMS(LED_LATCH_LIGHT, 3),
		ENUMS(LED_INIT_LIGHT, 3),
		ENUMS(LED_X_RADIUS_LIGHT, 3),
		ENUMS(LED_ORDER_LIGHT, 3),
		ENUMS(LED_Y_LIGHT, 3),
		ENUMS(LED_WIDTH_LIGHT, 3),
		ENUMS(LED_ZOOM_LIGHT, 3),
		ENUMS(LED_SPEED_CLDIV_LIGHT, 3),
		ENUMS(LED_RESOLUTION_LIGHT, 3),
		ENUMS(LED_OPT_LIGHT, 3),
		ENUMS(LED_OUTΑ_LIGHT, 3),
		ENUMS(LED_OUTΒ_LIGHT, 3),
		ENUMS(LED_GATEΑ_LIGHT, 3),
		ENUMS(LED_GATEΒ_LIGHT, 3),
		ENUMS(LED_CLOCK_OUT_LIGHT, 3),
		LIGHTS_LEN
	};

	// Fractal Calculation Category
	float center_x = DEFAULT_CENTER_X;
	float center_y = DEFAULT_CENTER_Y;
	float radius = DEFAULT_RADIUS;
	float zoom_norm = spanToZoomNorm(DEFAULT_SPAN);
	float res_norm = maxIterToResNorm(DEFAULT_MAX_ITER);
	float c_phase = DEFAULT_C_PHASE;

	// Sequencing & Quantising Categories
	int max_length = DEFAULT_MAX_LENGTH;
	float gate_pct = DEFAULT_GATE_PCT;
	int order_mode = DEFAULT_ORDER_MODE;
	float shift_val = DEFAULT_SHIFT_VAL;
	float width_val = DEFAULT_WIDTH_VAL;
	float speed_sec = DEFAULT_SPEED_SEC;
	int clock_div_idx = DEFAULT_CLOCK_DIV_IDX;
	float base_val = DEFAULT_BASE_VAL;
	float alpha_pos = DEFAULT_ALPHA_POS;
	float beta_pos = DEFAULT_BETA_POS;
	float target_v = DEFAULT_TARGET_V;
	float latch_pos = DEFAULT_LATCH_POS;

	// Dual-function knob tracking & mode sync state
	bool prev_latch_mode = false;
	bool prev_opt_mode = false;
	bool prev_ext_clock_active = false;
	int prev_order_mode = DEFAULT_ORDER_MODE;

	float last_length_gate_knob = 0.0f;
	float last_x_radius_knob = 0.0f;
	float last_order_shift_knob = 0.0f;
	float last_target_pos_knob = 0.0f;
	float last_speed_cldiv_knob = 0.0f;

	// Clock & Reset state
	dsp::SchmittTrigger clockTrigger;
	dsp::SchmittTrigger resetTrigger;
	dsp::PulseGenerator clockOutPulse;

	bool ext_clock_active = false;
	bool ever_had_clock = false;
	float time_since_clock_edge = 10.0f;
	float T_clk = 0.5f;
	int64_t ext_clk_count = 0;
	int64_t div_tick_base = 0;
	int64_t last_div_tick = 0;
	int last_synced_div_idx = DEFAULT_CLOCK_DIV_IDX;

	// Sequencer channels
	ChannelSequencer ch_alpha;
	ChannelSequencer ch_beta;

	// Midpoint crossing & LED envelopes
	bool prev_u_initialized = false;
	float prev_u_alpha = 0.0f;
	float prev_u_beta = 0.0f;
	float clock_out_led_env = 0.0f;

	// Init button timing
	float init_hold_time = 0.0f;
	bool init_long_triggered = false;
	float init_flash_timer = 0.0f;

	// Lock-free atomic triple-buffered worker communication
	WorkerParams param_slots[3];
	int audio_param_slot = 0;
	int worker_param_slot = 1;
	std::atomic<int> shared_param_state{(2 << 1) | 0};

	FractalSnapshot snapshots[3];
	int audio_snap_slot = 0;
	int worker_snap_slot = 1;
	std::atomic<int> shared_snap_state{(2 << 1) | 0};

	WorkerParams last_sent_params;
	float worker_throttle_timer = 1.0f;
	bool force_worker_update = true;

	std::atomic<bool> stop_worker{false};
	std::mutex worker_sleep_mutex;
	std::condition_variable worker_cv;
	std::thread worker_thread;

	// Normalized conversion helpers for dual-function knobs
	static inline float maxLengthToNorm(int v) {
		return rack::math::clamp((float)(v - 1) / 63.0f, 0.0f, 1.0f);
	}
	static inline int normToMaxLength(float n) {
		return rack::math::clamp((int)std::round(1.0f + rack::math::clamp(n, 0.0f, 1.0f) * 63.0f), 1, 64);
	}
	static inline float gateToNorm(float v) {
		return rack::math::clamp((v - 0.01f) / 0.98f, 0.0f, 1.0f);
	}
	static inline float normToGate(float n) {
		return rack::math::clamp(0.01f + rack::math::clamp(n, 0.0f, 1.0f) * 0.98f, 0.01f, 0.99f);
	}
	static inline float centerXToNorm(float v) {
		return rack::math::clamp((v + 1.5f) / 3.0f, 0.0f, 1.0f);
	}
	static inline float normToCenterX(float n) {
		return rack::math::clamp(-1.5f + rack::math::clamp(n, 0.0f, 1.0f) * 3.0f, -1.5f, 1.5f);
	}
	static inline float radiusToNorm(float v) {
		return rack::math::clamp((v - 0.92f) / (1.04f - 0.92f), 0.0f, 1.0f);
	}
	static inline float normToRadius(float n) {
		return rack::math::clamp(0.92f + rack::math::clamp(n, 0.0f, 1.0f) * (1.04f - 0.92f), 0.92f, 1.04f);
	}
	static inline float orderToNorm(int v) {
		return rack::math::clamp((float)v / 6.0f, 0.0f, 1.0f);
	}
	static inline int normToOrder(float n) {
		return rack::math::clamp((int)std::round(rack::math::clamp(n, 0.0f, 1.0f) * 6.0f), 0, 6);
	}
	static inline float shiftToNorm(float v) {
		return rack::math::clamp((v + 1.0f) / 2.0f, 0.0f, 1.0f);
	}
	static inline float normToShift(float n) {
		return rack::math::clamp(-1.0f + rack::math::clamp(n, 0.0f, 1.0f) * 2.0f, -1.0f, 1.0f);
	}
	static inline float targetToNorm(float v) {
		return rack::math::clamp((v - 0.02f) / 0.96f, 0.0f, 1.0f);
	}
	static inline float normToTarget(float n) {
		return rack::math::clamp(0.02f + rack::math::clamp(n, 0.0f, 1.0f) * 0.96f, 0.02f, 0.98f);
	}
	static inline float speedToNorm(float v) {
		return rack::math::clamp((60.0f - v) / 59.0f, 0.0f, 1.0f);
	}
	static inline float normToSpeed(float n) {
		return rack::math::clamp(60.0f - rack::math::clamp(n, 0.0f, 1.0f) * 59.0f, 1.0f, 60.0f);
	}
	static inline float divToNorm(int v) {
		return rack::math::clamp((float)v / 15.0f, 0.0f, 1.0f);
	}
	static inline int normToDiv(float n) {
		return rack::math::clamp((int)std::round(rack::math::clamp(n, 0.0f, 1.0f) * 15.0f), 0, 15);
	}

	void setKnobImmediate(int paramId, float val) {
		if (paramQuantities[paramId]) {
			float clamped = rack::math::clamp(val, paramQuantities[paramId]->minValue, paramQuantities[paramId]->maxValue);
			paramQuantities[paramId]->setImmediateValue(clamped);
		}
		else {
			params[paramId].setValue(val);
		}
	}

	void syncDualKnobsToState(bool latchMode, bool optMode, bool clocked) {
		last_length_gate_knob = optMode ? gateToNorm(gate_pct) : maxLengthToNorm(max_length);
		setKnobImmediate(KNOB_LENGTH_GATE_PARAM, last_length_gate_knob);

		last_x_radius_knob = optMode ? radiusToNorm(radius) : centerXToNorm(center_x);
		setKnobImmediate(KNOB_X_RADIUS_PARAM, last_x_radius_knob);

		last_order_shift_knob = latchMode ? shiftToNorm(shift_val) : orderToNorm(order_mode);
		setKnobImmediate(KNOB_ORDER_SHIFT_PARAM, last_order_shift_knob);

		last_target_pos_knob = latchMode ? rack::math::clamp(latch_pos, 0.0f, 1.0f) : targetToNorm(target_v);
		setKnobImmediate(KNOB_TARGET_POS_PARAM, last_target_pos_knob);

		last_speed_cldiv_knob = clocked ? divToNorm(clock_div_idx) : speedToNorm(speed_sec);
		setKnobImmediate(KNOB_SPEED_CLDIV_PARAM, last_speed_cldiv_knob);

		prev_latch_mode = latchMode;
		prev_opt_mode = optMode;
		prev_ext_clock_active = clocked;
	}

	void resetFractalCategory(bool optMode) {
		center_x = DEFAULT_CENTER_X;
		center_y = DEFAULT_CENTER_Y;
		radius = DEFAULT_RADIUS;
		zoom_norm = spanToZoomNorm(DEFAULT_SPAN);
		res_norm = maxIterToResNorm(DEFAULT_MAX_ITER);
		c_phase = DEFAULT_C_PHASE;

		setKnobImmediate(KNOB_Y_PARAM, center_y);
		setKnobImmediate(KNOB_ZOOM_PARAM, zoom_norm);
		setKnobImmediate(KNOB_RESOLUTION_PARAM, res_norm);
		setKnobImmediate(KNOB_C_PARAM, c_phase);

		last_x_radius_knob = optMode ? radiusToNorm(radius) : centerXToNorm(center_x);
		setKnobImmediate(KNOB_X_RADIUS_PARAM, last_x_radius_knob);

		force_worker_update = true;
	}

	void resetAllParameters(bool triggerFlash) {
		setKnobImmediate(BUTTON_LATCH_PARAM, 0.0f);
		setKnobImmediate(BUTTON_OPT_PARAM, 0.0f);

		center_x = DEFAULT_CENTER_X;
		center_y = DEFAULT_CENTER_Y;
		radius = DEFAULT_RADIUS;
		zoom_norm = spanToZoomNorm(DEFAULT_SPAN);
		res_norm = maxIterToResNorm(DEFAULT_MAX_ITER);
		c_phase = DEFAULT_C_PHASE;

		max_length = DEFAULT_MAX_LENGTH;
		gate_pct = DEFAULT_GATE_PCT;
		order_mode = DEFAULT_ORDER_MODE;
		prev_order_mode = DEFAULT_ORDER_MODE;
		shift_val = DEFAULT_SHIFT_VAL;
		width_val = DEFAULT_WIDTH_VAL;
		speed_sec = DEFAULT_SPEED_SEC;
		clock_div_idx = DEFAULT_CLOCK_DIV_IDX;
		base_val = DEFAULT_BASE_VAL;
		alpha_pos = DEFAULT_ALPHA_POS;
		beta_pos = DEFAULT_BETA_POS;
		target_v = DEFAULT_TARGET_V;
		latch_pos = DEFAULT_LATCH_POS;

		setKnobImmediate(KNOB_Y_PARAM, center_y);
		setKnobImmediate(KNOB_WIDTH_PARAM, width_val);
		setKnobImmediate(KNOB_ZOOM_PARAM, zoom_norm);
		setKnobImmediate(KNOB_RESOLUTION_PARAM, res_norm);
		setKnobImmediate(KNOB_BASE_PARAM, base_val);
		setKnobImmediate(KNOB_Α_PARAM, alpha_pos);
		setKnobImmediate(KNOB_Β_PARAM, beta_pos);
		setKnobImmediate(KNOB_C_PARAM, c_phase);

		syncDualKnobsToState(false, false, ext_clock_active);

		const FractalSnapshot& snap = snapshots[audio_snap_slot];
		ch_alpha.resetToStart(snap.alpha_len, order_mode);
		ch_beta.resetToStart(snap.beta_len, order_mode);
		ext_clk_count = 0;
		div_tick_base = 0;
		last_div_tick = 0;
		last_synced_div_idx = clock_div_idx;

		if (triggerFlash) {
			init_flash_timer = 0.15f;
		}
		force_worker_update = true;
	}

	// Custom ParamQuantities for accurate hover tooltips & per-knob Initialize
	struct LengthGateQuantity : ParamQuantity {
		std::string getLabel() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (m && m->params[BUTTON_OPT_PARAM].getValue() > 0.5f) {
				return "gate";
			}
			return "max_length";
		}
		std::string getDisplayValueString() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (!m) {
				return string::f("%d", DEFAULT_MAX_LENGTH);
			}
			if (m->params[BUTTON_OPT_PARAM].getValue() > 0.5f) {
				return string::f("%.0f%% (%.2f)", m->gate_pct * 100.f, m->gate_pct);
			}
			return string::f("%d", m->max_length);
		}
		std::string getUnit() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (m && m->params[BUTTON_OPT_PARAM].getValue() > 0.5f) {
				return "";
			}
			return " steps";
		}
		void reset() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (!m) {
				ParamQuantity::reset();
				return;
			}
			if (m->params[BUTTON_OPT_PARAM].getValue() > 0.5f) {
				m->gate_pct = DEFAULT_GATE_PCT;
				m->last_length_gate_knob = gateToNorm(m->gate_pct);
			}
			else {
				m->max_length = DEFAULT_MAX_LENGTH;
				m->last_length_gate_knob = maxLengthToNorm(m->max_length);
				m->force_worker_update = true;
			}
			setImmediateValue(m->last_length_gate_knob);
		}
	};

	struct XRadiusQuantity : ParamQuantity {
		std::string getLabel() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (m && m->params[BUTTON_OPT_PARAM].getValue() > 0.5f) {
				return "radius";
			}
			return "X";
		}
		std::string getDisplayValueString() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (!m) {
				return string::f("%.3f", DEFAULT_CENTER_X);
			}
			if (m->params[BUTTON_OPT_PARAM].getValue() > 0.5f) {
				return string::f("%.4f", m->radius);
			}
			return string::f("%.4f", m->center_x);
		}
		void reset() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (!m) {
				ParamQuantity::reset();
				return;
			}
			if (m->params[BUTTON_OPT_PARAM].getValue() > 0.5f) {
				m->radius = DEFAULT_RADIUS;
				m->last_x_radius_knob = radiusToNorm(m->radius);
			}
			else {
				m->center_x = DEFAULT_CENTER_X;
				m->last_x_radius_knob = centerXToNorm(m->center_x);
			}
			setImmediateValue(m->last_x_radius_knob);
			m->force_worker_update = true;
		}
	};

	struct OrderShiftQuantity : ParamQuantity {
		std::string getLabel() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (m && m->params[BUTTON_LATCH_PARAM].getValue() > 0.5f) {
				return "shift";
			}
			return "order";
		}
		std::string getDisplayValueString() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (!m) {
				return ORDER_LABELS[DEFAULT_ORDER_MODE];
			}
			if (m->params[BUTTON_LATCH_PARAM].getValue() > 0.5f) {
				return string::f("%+.3f", m->shift_val);
			}
			int idx = rack::math::clamp(m->order_mode, 0, 6);
			return ORDER_LABELS[idx];
		}
		void reset() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (!m) {
				ParamQuantity::reset();
				return;
			}
			if (m->params[BUTTON_LATCH_PARAM].getValue() > 0.5f) {
				m->shift_val = DEFAULT_SHIFT_VAL;
				m->last_order_shift_knob = shiftToNorm(m->shift_val);
			}
			else {
				m->order_mode = DEFAULT_ORDER_MODE;
				m->last_order_shift_knob = orderToNorm(m->order_mode);
			}
			setImmediateValue(m->last_order_shift_knob);
		}
	};

	struct TargetPosQuantity : ParamQuantity {
		std::string getLabel() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (m && m->params[BUTTON_LATCH_PARAM].getValue() > 0.5f) {
				return "position";
			}
			return "target";
		}
		std::string getDisplayValueString() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (!m) {
				return string::f("%.3f", DEFAULT_TARGET_V);
			}
			if (m->params[BUTTON_LATCH_PARAM].getValue() > 0.5f) {
				return string::f("%.3f", m->latch_pos);
			}
			return string::f("%.3f", m->target_v);
		}
		void reset() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (!m) {
				ParamQuantity::reset();
				return;
			}
			if (m->params[BUTTON_LATCH_PARAM].getValue() > 0.5f) {
				m->latch_pos = DEFAULT_LATCH_POS;
				m->last_target_pos_knob = m->latch_pos;
			}
			else {
				m->target_v = DEFAULT_TARGET_V;
				m->last_target_pos_knob = targetToNorm(m->target_v);
				m->force_worker_update = true;
			}
			setImmediateValue(m->last_target_pos_knob);
		}
	};

	struct SpeedClDivQuantity : ParamQuantity {
		std::string getLabel() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (m && m->ext_clock_active) {
				return "clock_divider";
			}
			return "speed";
		}
		std::string getDisplayValueString() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (!m) {
				return string::f("%.2f", DEFAULT_SPEED_SEC);
			}
			if (m->ext_clock_active) {
				int idx = rack::math::clamp(m->clock_div_idx, 0, 15);
				return CLOCK_DIV_LABELS[idx];
			}
			return string::f("%.2f", m->speed_sec);
		}
		std::string getUnit() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (m && m->ext_clock_active) {
				return "";
			}
			return " s";
		}
		void reset() override {
			Julia* m = dynamic_cast<Julia*>(module);
			if (!m) {
				ParamQuantity::reset();
				return;
			}
			if (m->ext_clock_active) {
				m->clock_div_idx = DEFAULT_CLOCK_DIV_IDX;
				m->last_speed_cldiv_knob = divToNorm(m->clock_div_idx);
			}
			else {
				m->speed_sec = DEFAULT_SPEED_SEC;
				m->last_speed_cldiv_knob = speedToNorm(m->speed_sec);
			}
			setImmediateValue(m->last_speed_cldiv_knob);
		}
	};

	struct ZoomQuantity : ParamQuantity {
		float getDisplayValue() override {
			return zoomNormToSpan(getValue());
		}
		void setDisplayValue(float displayValue) override {
			setImmediateValue(spanToZoomNorm(displayValue));
		}
	};

	struct ResolutionQuantity : ParamQuantity {
		float getDisplayValue() override {
			return (float)resNormToMaxIter(getValue());
		}
		void setDisplayValue(float displayValue) override {
			setImmediateValue(maxIterToResNorm((int)std::round(displayValue)));
		}
	};

	Julia() {
		config(PARAMS_LEN, INPUTS_LEN, OUTPUTS_LEN, LIGHTS_LEN);

		auto* latchSwitch = configSwitch(BUTTON_LATCH_PARAM, 0.f, 1.f, 0.f, "latch", {"Sequencer", "Latch"});
		latchSwitch->randomizeEnabled = false;

		auto* initBtn = configButton(BUTTON_INIT_PARAM, "init");
		initBtn->randomizeEnabled = false;

		auto* optSwitch = configSwitch(BUTTON_OPT_PARAM, 0.f, 1.f, 0.f, "opt", {"Off", "On"});
		optSwitch->randomizeEnabled = false;

		configParam<LengthGateQuantity>(KNOB_LENGTH_GATE_PARAM, 0.f, 1.f, maxLengthToNorm(DEFAULT_MAX_LENGTH), "max_length");
		configParam(KNOB_BASE_PARAM, 0.f, 5.f, DEFAULT_BASE_VAL, "base", " V");
		configParam<XRadiusQuantity>(KNOB_X_RADIUS_PARAM, 0.f, 1.f, centerXToNorm(DEFAULT_CENTER_X), "X");
		configParam<OrderShiftQuantity>(KNOB_ORDER_SHIFT_PARAM, 0.f, 1.f, orderToNorm(DEFAULT_ORDER_MODE), "order");
		configParam(KNOB_Α_PARAM, 0.f, 1.f, DEFAULT_ALPHA_POS, "α");
		configParam(KNOB_Y_PARAM, -1.5f, 1.5f, DEFAULT_CENTER_Y, "Y");
		configParam(KNOB_Β_PARAM, 0.f, 1.f, DEFAULT_BETA_POS, "β");
		configParam(KNOB_WIDTH_PARAM, 0.1f, 5.f, DEFAULT_WIDTH_VAL, "width", " V");
		configParam<ZoomQuantity>(KNOB_ZOOM_PARAM, 0.f, 1.f, spanToZoomNorm(DEFAULT_SPAN), "zoom");
		configParam(KNOB_C_PARAM, 0.f, 1.f, DEFAULT_C_PHASE, "c");
		configParam<SpeedClDivQuantity>(KNOB_SPEED_CLDIV_PARAM, 0.f, 1.f, speedToNorm(DEFAULT_SPEED_SEC), "speed", " s");
		configParam<ResolutionQuantity>(KNOB_RESOLUTION_PARAM, 0.f, 1.f, maxIterToResNorm(DEFAULT_MAX_ITER), "resolution");
		configParam<TargetPosQuantity>(KNOB_TARGET_POS_PARAM, 0.f, 1.f, targetToNorm(DEFAULT_TARGET_V), "target");

		configInput(INPUT_BASE_INPUT, "base (1V/Oct)");
		configInput(INPUT_Α_INPUT, "α CV");
		configInput(INPUT_Β_INPUT, "β CV");
		configInput(INPUT_C_INPUT, "c CV");
		configInput(INPUT_RESET_INPUT, "reset");
		configInput(INPUT_TARGET_POSITION_INPUT, "target / position CV");
		configInput(INPUT_CLOCK_INPUT, "clock in");

		configOutput(OUTPUT_OUTΑ_OUTPUT, "out α");
		configOutput(OUTPUT_OUTΒ_OUTPUT, "out β");
		configOutput(OUTPUT_GATEΑ_OUTPUT, "gate α / shifted α");
		configOutput(OUTPUT_GATEΒ_OUTPUT, "gate β / shifted β");
		configOutput(OUTPUT_CLOCK_OUT_OUTPUT, "clock out");

		configLight(LED_MAX_LENGTH_LIGHT, "max_length / gate");
		configLight(LED_LATCH_LIGHT, "latch");
		configLight(LED_INIT_LIGHT, "init");
		configLight(LED_X_RADIUS_LIGHT, "X / radius");
		configLight(LED_ORDER_LIGHT, "order / shift");
		configLight(LED_Y_LIGHT, "Y");
		configLight(LED_WIDTH_LIGHT, "width");
		configLight(LED_ZOOM_LIGHT, "zoom");
		configLight(LED_SPEED_CLDIV_LIGHT, "speed / clock_divider");
		configLight(LED_RESOLUTION_LIGHT, "resolution");
		configLight(LED_OPT_LIGHT, "opt");
		configLight(LED_OUTΑ_LIGHT, "out α");
		configLight(LED_OUTΒ_LIGHT, "out β");
		configLight(LED_GATEΑ_LIGHT, "gate α");
		configLight(LED_GATEΒ_LIGHT, "gate β");
		configLight(LED_CLOCK_OUT_LIGHT, "clock out");

		syncDualKnobsToState(false, false, false);

		// Precompute initial fractal snapshot synchronously so sample 0 has valid data
		WorkerParams initWp;
		std::vector<double> ra, rb, fa, fb;
		ra.reserve(SCAN_RES);
		rb.reserve(SCAN_RES);
		fa.reserve(MAX_SEQ_STEPS);
		fb.reserve(MAX_SEQ_STEPS);
		evaluateFractalSnapshot(initWp, snapshots[0], ra, rb, fa, fb);
		snapshots[1] = snapshots[0];
		snapshots[2] = snapshots[0];
		last_sent_params = initWp;
		force_worker_update = false;

		ch_alpha.resetToStart(snapshots[0].alpha_len, order_mode);
		ch_beta.resetToStart(snapshots[0].beta_len, order_mode);

		clockTrigger.s = dsp::SchmittTrigger::LOW;
		resetTrigger.s = dsp::SchmittTrigger::LOW;

		worker_thread = std::thread([this]() {
			workerLoop();
		});
	}

	~Julia() override {
		stop_worker.store(true, std::memory_order_release);
		worker_cv.notify_all();
		if (worker_thread.joinable()) {
			worker_thread.join();
		}
	}

	void workerLoop() {
		std::vector<double> raw_alpha;
		std::vector<double> raw_beta;
		std::vector<double> folded_alpha;
		std::vector<double> folded_beta;
		raw_alpha.reserve(SCAN_RES);
		raw_beta.reserve(SCAN_RES);
		folded_alpha.reserve(MAX_SEQ_STEPS);
		folded_beta.reserve(MAX_SEQ_STEPS);

		while (!stop_worker.load(std::memory_order_acquire)) {
			int pstate = shared_param_state.load(std::memory_order_acquire);
			if (pstate & 1) {
				int prev = shared_param_state.exchange((worker_param_slot << 1) | 0, std::memory_order_acq_rel);
				worker_param_slot = prev >> 1;
				const WorkerParams wp = param_slots[worker_param_slot];

				evaluateFractalSnapshot(wp, snapshots[worker_snap_slot], raw_alpha, raw_beta, folded_alpha, folded_beta);

				int prev_snap = shared_snap_state.exchange((worker_snap_slot << 1) | 1, std::memory_order_acq_rel);
				worker_snap_slot = prev_snap >> 1;
			}
			else {
				std::unique_lock<std::mutex> lock(worker_sleep_mutex);
				worker_cv.wait_for(lock, std::chrono::milliseconds(8), [this]() {
					return stop_worker.load(std::memory_order_acquire) ||
					       (shared_param_state.load(std::memory_order_acquire) & 1);
				});
			}
		}
	}

	void onReset() override {
		resetAllParameters(false);
	}

	void onRandomize() override {
		bool latchMode = params[BUTTON_LATCH_PARAM].getValue() > 0.5f;
		bool optMode = params[BUTTON_OPT_PARAM].getValue() > 0.5f;

		center_x = normToCenterX(rack::random::uniform());
		radius = normToRadius(rack::random::uniform());
		max_length = normToMaxLength(rack::random::uniform());
		gate_pct = normToGate(rack::random::uniform());
		order_mode = normToOrder(rack::random::uniform());
		shift_val = normToShift(rack::random::uniform());
		target_v = normToTarget(rack::random::uniform());
		latch_pos = rack::random::uniform();
		speed_sec = normToSpeed(rack::random::uniform());
		clock_div_idx = normToDiv(rack::random::uniform());

		syncDualKnobsToState(latchMode, optMode, ext_clock_active);
		force_worker_update = true;
	}

	json_t* dataToJson() override {
		json_t* rootJ = json_object();
		json_object_set_new(rootJ, "max_length", json_integer(max_length));
		json_object_set_new(rootJ, "gate_pct", json_real(gate_pct));
		json_object_set_new(rootJ, "center_x", json_real(center_x));
		json_object_set_new(rootJ, "radius", json_real(radius));
		json_object_set_new(rootJ, "order_mode", json_integer(order_mode));
		json_object_set_new(rootJ, "shift_val", json_real(shift_val));
		json_object_set_new(rootJ, "target_v", json_real(target_v));
		json_object_set_new(rootJ, "latch_pos", json_real(latch_pos));
		json_object_set_new(rootJ, "speed_sec", json_real(speed_sec));
		json_object_set_new(rootJ, "clock_div_idx", json_integer(clock_div_idx));
		return rootJ;
	}

	void dataFromJson(json_t* rootJ) override {
		if (json_t* j = json_object_get(rootJ, "max_length")) {
			max_length = rack::math::clamp((int)json_integer_value(j), 1, 64);
		}
		if (json_t* j = json_object_get(rootJ, "gate_pct")) {
			gate_pct = rack::math::clamp((float)json_number_value(j), 0.01f, 0.99f);
		}
		if (json_t* j = json_object_get(rootJ, "center_x")) {
			center_x = rack::math::clamp((float)json_number_value(j), -1.5f, 1.5f);
		}
		if (json_t* j = json_object_get(rootJ, "radius")) {
			radius = rack::math::clamp((float)json_number_value(j), 0.92f, 1.04f);
		}
		if (json_t* j = json_object_get(rootJ, "order_mode")) {
			order_mode = rack::math::clamp((int)json_integer_value(j), 0, 6);
			prev_order_mode = order_mode;
		}
		if (json_t* j = json_object_get(rootJ, "shift_val")) {
			shift_val = rack::math::clamp((float)json_number_value(j), -1.0f, 1.0f);
		}
		if (json_t* j = json_object_get(rootJ, "target_v")) {
			target_v = rack::math::clamp((float)json_number_value(j), 0.02f, 0.98f);
		}
		if (json_t* j = json_object_get(rootJ, "latch_pos")) {
			latch_pos = rack::math::clamp((float)json_number_value(j), 0.0f, 1.0f);
		}
		if (json_t* j = json_object_get(rootJ, "speed_sec")) {
			speed_sec = rack::math::clamp((float)json_number_value(j), 1.0f, 60.0f);
		}
		if (json_t* j = json_object_get(rootJ, "clock_div_idx")) {
			clock_div_idx = rack::math::clamp((int)json_integer_value(j), 0, 15);
			last_synced_div_idx = clock_div_idx;
		}

		bool latchMode = params[BUTTON_LATCH_PARAM].getValue() > 0.5f;
		bool optMode = params[BUTTON_OPT_PARAM].getValue() > 0.5f;
		syncDualKnobsToState(latchMode, optMode, ext_clock_active);
		force_worker_update = true;
	}

	inline void setRgbLight(int baseLightId, float r, float g, float b) {
		lights[baseLightId + 0].setBrightness(r);
		lights[baseLightId + 1].setBrightness(g);
		lights[baseLightId + 2].setBrightness(b);
	}

	inline void setParamLed(int baseLightId, float t, bool latchMode) {
		float tc = rack::math::clamp(t, 0.0f, 1.0f);
		if (!latchMode) {
			// SEQUENCER: Yellow (1, 1, 0) at t=0 -> Red (1, 0, 0) at t=1
			setRgbLight(baseLightId, 1.0f, 1.0f - tc, 0.0f);
		}
		else {
			// LATCH: Blue (0, 0, 1) at t=0 -> Magenta (1, 0, 1) at t=1
			setRgbLight(baseLightId, tc, 0.0f, 1.0f);
		}
	}

	void process(const ProcessArgs& args) override {
		// Pull latest published fractal snapshot (lock-free, O(1))
		int sstate = shared_snap_state.load(std::memory_order_relaxed);
		if (sstate & 1) {
			int prev = shared_snap_state.exchange((audio_snap_slot << 1) | 0, std::memory_order_acq_rel);
			audio_snap_slot = prev >> 1;
		}
		const FractalSnapshot& snap = snapshots[audio_snap_slot];

		// 1. External Clock Detection (Section 4.2)
		bool clock_edge_now = false;
		bool clock_just_activated = false;
		if (inputs[INPUT_CLOCK_INPUT].isConnected()) {
			time_since_clock_edge += args.sampleTime;
			if (clockTrigger.process(inputs[INPUT_CLOCK_INPUT].getVoltage(), 0.1f, 1.0f)) {
				if (ever_had_clock && time_since_clock_edge <= 2.0f) {
					T_clk = rack::math::clamp(time_since_clock_edge, 0.002f, 2.0f);
					ext_clk_count++;
				}
				else {
					ext_clk_count = 0;
					div_tick_base = 0;
					last_div_tick = 0;
					clock_just_activated = true;
				}
				ever_had_clock = true;
				time_since_clock_edge = 0.0f;
				clock_edge_now = true;
			}
		}
		else {
			clockTrigger.s = dsp::SchmittTrigger::LOW;
			ever_had_clock = false;
			time_since_clock_edge = 10.0f;
		}
		ext_clock_active = inputs[INPUT_CLOCK_INPUT].isConnected() && ever_had_clock && (time_since_clock_edge <= 2.0f);

		// 2. Button states & Init handling (Section 1 & Section 6.4)
		bool latchMode = params[BUTTON_LATCH_PARAM].getValue() > 0.5f;
		bool optMode = params[BUTTON_OPT_PARAM].getValue() > 0.5f;
		bool initHeld = params[BUTTON_INIT_PARAM].getValue() > 0.5f;

		if (init_flash_timer > 0.0f) {
			init_flash_timer = std::max(0.0f, init_flash_timer - args.sampleTime);
		}

		if (initHeld) {
			init_hold_time += args.sampleTime;
			if (init_hold_time >= 3.0f && !init_long_triggered) {
				resetAllParameters(true);
				init_long_triggered = true;
				latchMode = false;
				optMode = false;
			}
		}
		else {
			if (init_hold_time > 0.0f && !init_long_triggered) {
				resetFractalCategory(optMode);
				init_flash_timer = 0.15f;
			}
			init_hold_time = 0.0f;
			init_long_triggered = false;
		}

		// 3. Mode-toggle sync & Dual-Function Knobs (Section 2)
		if (optMode != prev_opt_mode) {
			last_length_gate_knob = optMode ? gateToNorm(gate_pct) : maxLengthToNorm(max_length);
			setKnobImmediate(KNOB_LENGTH_GATE_PARAM, last_length_gate_knob);

			last_x_radius_knob = optMode ? radiusToNorm(radius) : centerXToNorm(center_x);
			setKnobImmediate(KNOB_X_RADIUS_PARAM, last_x_radius_knob);

			prev_opt_mode = optMode;
		}
		else {
			float cur_lg = params[KNOB_LENGTH_GATE_PARAM].getValue();
			if (std::abs(cur_lg - last_length_gate_knob) > 1e-5f) {
				if (optMode) {
					gate_pct = normToGate(cur_lg);
				}
				else {
					max_length = normToMaxLength(cur_lg);
				}
				last_length_gate_knob = cur_lg;
			}

			float cur_xr = params[KNOB_X_RADIUS_PARAM].getValue();
			if (std::abs(cur_xr - last_x_radius_knob) > 1e-5f) {
				if (optMode) {
					radius = normToRadius(cur_xr);
				}
				else {
					center_x = normToCenterX(cur_xr);
				}
				last_x_radius_knob = cur_xr;
			}
		}

		if (latchMode != prev_latch_mode) {
			last_order_shift_knob = latchMode ? shiftToNorm(shift_val) : orderToNorm(order_mode);
			setKnobImmediate(KNOB_ORDER_SHIFT_PARAM, last_order_shift_knob);

			last_target_pos_knob = latchMode ? rack::math::clamp(latch_pos, 0.0f, 1.0f) : targetToNorm(target_v);
			setKnobImmediate(KNOB_TARGET_POS_PARAM, last_target_pos_knob);

			prev_latch_mode = latchMode;
		}
		else {
			float cur_os = params[KNOB_ORDER_SHIFT_PARAM].getValue();
			if (std::abs(cur_os - last_order_shift_knob) > 1e-5f) {
				if (latchMode) {
					shift_val = normToShift(cur_os);
				}
				else {
					order_mode = normToOrder(cur_os);
				}
				last_order_shift_knob = cur_os;
			}

			float cur_tp = params[KNOB_TARGET_POS_PARAM].getValue();
			if (std::abs(cur_tp - last_target_pos_knob) > 1e-5f) {
				if (latchMode) {
					latch_pos = rack::math::clamp(cur_tp, 0.0f, 1.0f);
				}
				else {
					target_v = normToTarget(cur_tp);
				}
				last_target_pos_knob = cur_tp;
			}
		}

		if (ext_clock_active != prev_ext_clock_active) {
			last_speed_cldiv_knob = ext_clock_active ? divToNorm(clock_div_idx) : speedToNorm(speed_sec);
			setKnobImmediate(KNOB_SPEED_CLDIV_PARAM, last_speed_cldiv_knob);
			prev_ext_clock_active = ext_clock_active;
		}
		else {
			float cur_sc = params[KNOB_SPEED_CLDIV_PARAM].getValue();
			if (std::abs(cur_sc - last_speed_cldiv_knob) > 1e-5f) {
				if (ext_clock_active) {
					clock_div_idx = normToDiv(cur_sc);
				}
				else {
					speed_sec = normToSpeed(cur_sc);
				}
				last_speed_cldiv_knob = cur_sc;
			}
		}

		if (order_mode != prev_order_mode) {
			if (order_mode == 1 || order_mode == 3 || order_mode == 5) {
				ch_alpha.dir = -1;
				ch_beta.dir = -1;
			}
			else if (order_mode == 0 || order_mode == 2 || order_mode == 4) {
				ch_alpha.dir = 1;
				ch_beta.dir = 1;
			}
			prev_order_mode = order_mode;
		}

		// Read single-function knobs
		center_y = params[KNOB_Y_PARAM].getValue();
		width_val = params[KNOB_WIDTH_PARAM].getValue();
		zoom_norm = params[KNOB_ZOOM_PARAM].getValue();
		res_norm = params[KNOB_RESOLUTION_PARAM].getValue();
		base_val = params[KNOB_BASE_PARAM].getValue();
		alpha_pos = params[KNOB_Α_PARAM].getValue();
		beta_pos = params[KNOB_Β_PARAM].getValue();
		c_phase = params[KNOB_C_PARAM].getValue();

		float span = zoomNormToSpan(zoom_norm);
		int max_iter = resNormToMaxIter(res_norm);

		// 4. CV Modulation Inputs (Section 2)
		float eff_base = rack::math::clamp(base_val + inputs[INPUT_BASE_INPUT].getVoltage(), 0.0f, 5.0f);
		float eff_alpha = rack::math::clamp(alpha_pos + inputs[INPUT_Α_INPUT].getVoltage() * 0.2f, 0.0f, 1.0f);
		float eff_beta = rack::math::clamp(beta_pos + inputs[INPUT_Β_INPUT].getVoltage() * 0.2f, 0.0f, 1.0f);
		float eff_c = rack::math::eucMod(c_phase + inputs[INPUT_C_INPUT].getVoltage() * 0.2f, 1.0f);
		if (eff_c >= 1.0f || eff_c < 0.0f) {
			eff_c = 0.0f;
		}
		float target_cv = inputs[INPUT_TARGET_POSITION_INPUT].getVoltage() * 0.2f;
		float eff_target = rack::math::clamp(target_v + target_cv, 0.02f, 0.98f);
		float eff_latch_pos = rack::math::clamp(latch_pos + target_cv, 0.0f, 1.0f);

		// 5. Throttled (~60 Hz) lock-free dispatch to background worker thread
		worker_throttle_timer += args.sampleTime;
		if (force_worker_update || worker_throttle_timer >= (1.0f / 60.0f)) {
			WorkerParams wp;
			wp.center_x = center_x;
			wp.center_y = center_y;
			wp.radius = radius;
			wp.span = span;
			wp.max_iter = max_iter;
			wp.eff_c = eff_c;
			wp.eff_alpha = eff_alpha;
			wp.eff_beta = eff_beta;
			wp.eff_target = eff_target;
			wp.max_length = max_length;

			if (force_worker_update || !wp.approxEquals(last_sent_params)) {
				param_slots[audio_param_slot] = wp;
				int prev_p = shared_param_state.exchange((audio_param_slot << 1) | 1, std::memory_order_acq_rel);
				audio_param_slot = prev_p >> 1;
				last_sent_params = wp;
				worker_throttle_timer = 0.0f;
				force_worker_update = false;
			}
			else {
				worker_throttle_timer = 1.0f / 60.0f;
			}
		}

		// 6. Reset Input Handling (Section 6.3)
		int na = snap.alpha_len;
		int nb = snap.beta_len;
		if (inputs[INPUT_RESET_INPUT].isConnected()) {
			if (resetTrigger.process(inputs[INPUT_RESET_INPUT].getVoltage(), 0.1f, 1.0f)) {
				ch_alpha.resetToStart(na, order_mode);
				ch_beta.resetToStart(nb, order_mode);
				ext_clk_count = 0;
				div_tick_base = 0;
				last_div_tick = 0;
			}
		}
		else {
			resetTrigger.s = dsp::SchmittTrigger::LOW;
		}

		// Clamp step indices whenever sequence length changes dynamically
		if (na > 0) {
			ch_alpha.step_idx = rack::math::clamp(ch_alpha.step_idx, 0, na - 1);
		}
		else {
			ch_alpha.step_idx = 0;
		}
		if (nb > 0) {
			ch_beta.step_idx = rack::math::clamp(ch_beta.step_idx, 0, nb - 1);
		}
		else {
			ch_beta.step_idx = 0;
		}

		// 7. Transport & Output Evaluation (Sections 4, 5, 6)
		float u_out_alpha = 0.0f;
		float u_out_beta = 0.0f;
		float V_out_alpha = 0.0f;
		float V_out_beta = 0.0f;
		float V_gate_alpha = 0.0f;
		float V_gate_beta = 0.0f;

		if (!latchMode) {
			// Mode 1: SEQUENCER Mode
			if (!ext_clock_active) {
				// 4.2.A Free-Running Mode
				float T_loop = speed_sec;

				if (na > 0) {
					float D_a = std::max(0.005f, snap.alpha_dist[ch_alpha.step_idx] * T_loop);
					ch_alpha.step_timer += args.sampleTime;
					while (ch_alpha.step_timer >= D_a) {
						ch_alpha.step_timer -= D_a;
						ch_alpha.advanceStep(na, order_mode);
						D_a = std::max(0.005f, snap.alpha_dist[ch_alpha.step_idx] * T_loop);
					}
					u_out_alpha = snap.out_alpha_x[ch_alpha.step_idx];
					ch_alpha.held_u = u_out_alpha;
					ch_alpha.has_played = true;
					V_out_alpha = rack::math::clamp(eff_base + u_out_alpha * width_val, 0.0f, 5.0f);
					V_gate_alpha = (ch_alpha.step_timer < gate_pct * D_a) ? 10.0f : 0.0f;
				}
				else {
					u_out_alpha = ch_alpha.has_played ? ch_alpha.held_u : 0.0f;
					V_out_alpha = rack::math::clamp(eff_base + u_out_alpha * width_val, 0.0f, 5.0f);
					V_gate_alpha = 0.0f;
				}

				if (nb > 0) {
					float D_b = std::max(0.005f, snap.beta_dist[ch_beta.step_idx] * T_loop);
					ch_beta.step_timer += args.sampleTime;
					while (ch_beta.step_timer >= D_b) {
						ch_beta.step_timer -= D_b;
						ch_beta.advanceStep(nb, order_mode);
						D_b = std::max(0.005f, snap.beta_dist[ch_beta.step_idx] * T_loop);
					}
					u_out_beta = snap.out_beta_y[ch_beta.step_idx];
					ch_beta.held_u = u_out_beta;
					ch_beta.has_played = true;
					V_out_beta = rack::math::clamp(eff_base + u_out_beta * width_val, 0.0f, 5.0f);
					V_gate_beta = (ch_beta.step_timer < gate_pct * D_b) ? 10.0f : 0.0f;
				}
				else {
					u_out_beta = ch_beta.has_played ? ch_beta.held_u : 0.0f;
					V_out_beta = rack::math::clamp(eff_base + u_out_beta * width_val, 0.0f, 5.0f);
					V_gate_beta = 0.0f;
				}
			}
			else {
				// 4.2.B Clocked Mode
				int div_idx = rack::math::clamp(clock_div_idx, 0, 15);
				float ratio = CLOCK_RATIOS[div_idx];
				float T_div = std::max(0.001f, T_clk / ratio);

				float sub_phase = clock_edge_now ? 0.0f : std::min(0.9999f, time_since_clock_edge / std::max(0.002f, T_clk));
				if (div_idx != last_synced_div_idx) {
					div_tick_base = last_div_tick - (int64_t)std::floor((double)sub_phase * (double)ratio + 1e-9);
					ext_clk_count = 0;
					last_synced_div_idx = div_idx;
				}

				double total_div_pos = (double)div_tick_base + ((double)ext_clk_count + (double)sub_phase) * (double)ratio;
				int64_t cur_div_tick = (int64_t)std::floor(total_div_pos + 1e-9);
				int64_t delta_ticks = 0;
				if (clock_just_activated) {
					last_div_tick = cur_div_tick;
					ch_alpha.ticks_in_step = 0;
					ch_alpha.step_elapsed_time = 0.0f;
					ch_beta.ticks_in_step = 0;
					ch_beta.step_elapsed_time = 0.0f;
				}
				else if (cur_div_tick > last_div_tick) {
					delta_ticks = std::min<int64_t>(cur_div_tick - last_div_tick, 64);
					last_div_tick = cur_div_tick;
				}

				// Channel Alpha clocked transport
				if (na > 0) {
					int Q_a[MAX_SEQ_STEPS];
					computeQuantizedTicks(snap.alpha_dist, na, Q_a);
					ch_alpha.step_elapsed_time += args.sampleTime;
					for (int64_t t = 0; t < delta_ticks; ++t) {
						ch_alpha.ticks_in_step++;
						int req = Q_a[ch_alpha.step_idx];
						if (ch_alpha.ticks_in_step >= req) {
							ch_alpha.ticks_in_step = 0;
							ch_alpha.step_elapsed_time = 0.0f;
							ch_alpha.advanceStep(na, order_mode);
						}
					}
					float D_a = std::max(0.005f, (float)Q_a[ch_alpha.step_idx] * T_div);
					u_out_alpha = snap.out_alpha_x[ch_alpha.step_idx];
					ch_alpha.held_u = u_out_alpha;
					ch_alpha.has_played = true;
					V_out_alpha = rack::math::clamp(eff_base + u_out_alpha * width_val, 0.0f, 5.0f);
					V_gate_alpha = (ch_alpha.step_elapsed_time < gate_pct * D_a) ? 10.0f : 0.0f;
				}
				else {
					u_out_alpha = ch_alpha.has_played ? ch_alpha.held_u : 0.0f;
					V_out_alpha = rack::math::clamp(eff_base + u_out_alpha * width_val, 0.0f, 5.0f);
					V_gate_alpha = 0.0f;
				}

				// Channel Beta clocked transport
				if (nb > 0) {
					int Q_b[MAX_SEQ_STEPS];
					computeQuantizedTicks(snap.beta_dist, nb, Q_b);
					ch_beta.step_elapsed_time += args.sampleTime;
					for (int64_t t = 0; t < delta_ticks; ++t) {
						ch_beta.ticks_in_step++;
						int req = Q_b[ch_beta.step_idx];
						if (ch_beta.ticks_in_step >= req) {
							ch_beta.ticks_in_step = 0;
							ch_beta.step_elapsed_time = 0.0f;
							ch_beta.advanceStep(nb, order_mode);
						}
					}
					float D_b = std::max(0.005f, (float)Q_b[ch_beta.step_idx] * T_div);
					u_out_beta = snap.out_beta_y[ch_beta.step_idx];
					ch_beta.held_u = u_out_beta;
					ch_beta.has_played = true;
					V_out_beta = rack::math::clamp(eff_base + u_out_beta * width_val, 0.0f, 5.0f);
					V_gate_beta = (ch_beta.step_elapsed_time < gate_pct * D_b) ? 10.0f : 0.0f;
				}
				else {
					u_out_beta = ch_beta.has_played ? ch_beta.held_u : 0.0f;
					V_out_beta = rack::math::clamp(eff_base + u_out_beta * width_val, 0.0f, 5.0f);
					V_gate_beta = 0.0f;
				}
			}
		}
		else {
			// Mode 2: LATCH Mode (Section 5) — sequencer transports remain frozen
			float p1 = eff_latch_pos;
			float p2 = bounce01(p1 + shift_val);

			double v_out_alpha = sample_axis(snap.alpha_samples, p1);
			double v_gate_alpha = sample_axis(snap.alpha_samples, p2);
			double v_out_beta = sample_axis(snap.beta_samples, p1);
			double v_gate_beta = sample_axis(snap.beta_samples, p2);

			double denom_a = std::max(1e-6, snap.v_alpha_max - snap.v_alpha_min);
			double denom_b = std::max(1e-6, snap.v_beta_max - snap.v_beta_min);

			u_out_alpha = (float)clampDouble((v_out_alpha - snap.v_alpha_min) / denom_a, 0.0, 1.0);
			float u_gate_alpha = (float)clampDouble((v_gate_alpha - snap.v_alpha_min) / denom_a, 0.0, 1.0);
			u_out_beta = (float)clampDouble((v_out_beta - snap.v_beta_min) / denom_b, 0.0, 1.0);
			float u_gate_beta = (float)clampDouble((v_gate_beta - snap.v_beta_min) / denom_b, 0.0, 1.0);

			V_out_alpha = rack::math::clamp(eff_base + u_out_alpha * width_val, 0.0f, 5.0f);
			V_out_beta = rack::math::clamp(eff_base + u_out_beta * width_val, 0.0f, 5.0f);
			V_gate_alpha = rack::math::clamp(eff_base + u_gate_alpha * width_val, 0.0f, 5.0f);
			V_gate_beta = rack::math::clamp(eff_base + u_gate_beta * width_val, 0.0f, 5.0f);
		}

		// 8. Clock Out Midpoint Crossing (Section 6.2)
		if (!prev_u_initialized) {
			prev_u_alpha = u_out_alpha;
			prev_u_beta = u_out_beta;
			prev_u_initialized = true;
		}
		else {
			bool alpha_cross = (prev_u_alpha < 0.5f && u_out_alpha >= 0.5f) || (prev_u_alpha > 0.5f && u_out_alpha <= 0.5f);
			bool beta_cross = (prev_u_beta < 0.5f && u_out_beta >= 0.5f) || (prev_u_beta > 0.5f && u_out_beta <= 0.5f);
			if (alpha_cross || beta_cross) {
				clockOutPulse.trigger(1e-3f);
				clock_out_led_env = 1.0f;
			}
			prev_u_alpha = u_out_alpha;
			prev_u_beta = u_out_beta;
		}

		bool clk_pulse_high = clockOutPulse.process(args.sampleTime);
		float V_clock_out = clk_pulse_high ? 10.0f : 0.0f;
		if (clk_pulse_high) {
			clock_out_led_env = 1.0f;
		}
		else if (clock_out_led_env > 0.0f) {
			clock_out_led_env = std::max(0.0f, clock_out_led_env - args.sampleTime / 0.05f);
		}

		// Write outputs
		outputs[OUTPUT_OUTΑ_OUTPUT].setVoltage(V_out_alpha);
		outputs[OUTPUT_OUTΒ_OUTPUT].setVoltage(V_out_beta);
		outputs[OUTPUT_GATEΑ_OUTPUT].setVoltage(V_gate_alpha);
		outputs[OUTPUT_GATEΒ_OUTPUT].setVoltage(V_gate_beta);
		outputs[OUTPUT_CLOCK_OUT_OUTPUT].setVoltage(V_clock_out);

		// 9. RGB LED Logic (Section 7)
		setParamLed(LED_MAX_LENGTH_LIGHT, optMode ? gateToNorm(gate_pct) : maxLengthToNorm(max_length), latchMode);
		setParamLed(LED_X_RADIUS_LIGHT, optMode ? radiusToNorm(radius) : centerXToNorm(center_x), latchMode);
		setParamLed(LED_ORDER_LIGHT, latchMode ? shiftToNorm(shift_val) : orderToNorm(order_mode), latchMode);
		setParamLed(LED_Y_LIGHT, centerXToNorm(center_y), latchMode);
		setParamLed(LED_WIDTH_LIGHT, (width_val - 0.1f) / 4.9f, latchMode);
		setParamLed(LED_ZOOM_LIGHT, zoom_norm, latchMode);
		setParamLed(LED_SPEED_CLDIV_LIGHT, ext_clock_active ? divToNorm(clock_div_idx) : speedToNorm(speed_sec), latchMode);
		setParamLed(LED_RESOLUTION_LIGHT, res_norm, latchMode);

		// Button LEDs
		if (latchMode) {
			setRgbLight(LED_LATCH_LIGHT, 1.0f, 0.0f, 1.0f);
		}
		else {
			setRgbLight(LED_LATCH_LIGHT, 0.0f, 0.0f, 0.0f);
		}

		if (!optMode) {
			setRgbLight(LED_OPT_LIGHT, 0.0f, 0.0f, 0.0f);
		}
		else if (!latchMode) {
			setRgbLight(LED_OPT_LIGHT, 1.0f, 1.0f, 0.0f);
		}
		else {
			setRgbLight(LED_OPT_LIGHT, 1.0f, 0.0f, 1.0f);
		}

		if (init_flash_timer > 0.0f) {
			setRgbLight(LED_INIT_LIGHT, 1.0f, 1.0f, 1.0f);
		}
		else if (initHeld && !init_long_triggered) {
			float p = rack::math::clamp(init_hold_time / 3.0f, 0.0f, 1.0f);
			setRgbLight(LED_INIT_LIGHT, 1.0f, 1.0f - p, 0.0f);
		}
		else {
			setRgbLight(LED_INIT_LIGHT, 0.0f, 0.0f, 0.0f);
		}

		// Output LEDs
		float b_out_a = rack::math::clamp(V_out_alpha / 5.0f, 0.0f, 1.0f);
		float b_out_b = rack::math::clamp(V_out_beta / 5.0f, 0.0f, 1.0f);
		float b_gate_a = latchMode ? rack::math::clamp(V_gate_alpha / 5.0f, 0.0f, 1.0f)
		                           : rack::math::clamp(V_gate_alpha / 10.0f, 0.0f, 1.0f);
		float b_gate_b = latchMode ? rack::math::clamp(V_gate_beta / 5.0f, 0.0f, 1.0f)
		                           : rack::math::clamp(V_gate_beta / 10.0f, 0.0f, 1.0f);
		float b_clk = rack::math::clamp(clock_out_led_env, 0.0f, 1.0f);

		setRgbLight(LED_OUTΑ_LIGHT, 0.0f, b_out_a, 0.0f);
		setRgbLight(LED_OUTΒ_LIGHT, 0.0f, b_out_b, b_out_b);
		setRgbLight(LED_GATEΑ_LIGHT, 0.0f, b_gate_a, 0.0f);
		setRgbLight(LED_GATEΒ_LIGHT, 0.0f, b_gate_b, b_gate_b);
		setRgbLight(LED_CLOCK_OUT_LIGHT, b_clk, b_clk, b_clk);
	}
};

struct JuliaJack : app::SvgPort {
    JuliaJack() {
        setSvg(Svg::load(asset::plugin(pluginInstance, "res/jack.svg")));
    }
};

struct JuliaKnob : RoundKnob {
    JuliaKnob() {
        setSvg(Svg::load(asset::plugin(pluginInstance, "res/knob_wnb.svg")));
        // Optional: disable Rack's procedural shadow if your SVG already draws its own
        // shadow->opacity = 0.f;
    }
};

// Toggle switch (for BUTTON_LATCH and BUTTON_OPT)
struct JuliaToggleButton : app::SvgSwitch {
    JuliaToggleButton() {
        momentary = false; // Click cycles 0 -> 1 -> 0
        latch = true;      // Visual: pops back to frame 0 on mouse release while staying ON
        addFrame(Svg::load(asset::plugin(pluginInstance, "res/button_up.svg")));
        addFrame(Svg::load(asset::plugin(pluginInstance, "res/button_down.svg")));
        // shadow->opacity = 0.f; // Uncomment if your SVG already draws a shadow
    }
};

// Momentary push-button (for BUTTON_INIT)
struct JuliaMomentaryButton : app::SvgSwitch {
    JuliaMomentaryButton() {
        momentary = true;  // 1 while held, 0 on release
        addFrame(Svg::load(asset::plugin(pluginInstance, "res/button_up.svg")));
        addFrame(Svg::load(asset::plugin(pluginInstance, "res/button_down.svg")));
        // shadow->opacity = 0.f;
    }
};

struct JuliaWidget : ModuleWidget {
	JuliaWidget(Julia* module) {
		setModule(module);
		setPanel(createPanel(asset::plugin(pluginInstance, "res/julia_panel.svg")));

		addChild(createWidget<ScrewSilver>(Vec(RACK_GRID_WIDTH, 0)));
		addChild(createWidget<ScrewSilver>(Vec(box.size.x - 2 * RACK_GRID_WIDTH, 0)));
		addChild(createWidget<ScrewSilver>(Vec(RACK_GRID_WIDTH, RACK_GRID_HEIGHT - RACK_GRID_WIDTH)));
		addChild(createWidget<ScrewSilver>(Vec(box.size.x - 2 * RACK_GRID_WIDTH, RACK_GRID_HEIGHT - RACK_GRID_WIDTH)));

		addParam(createParamCentered<JuliaToggleButton>(mm2px(Vec(62.748, 13.843)), module, Julia::BUTTON_LATCH_PARAM));
		addParam(createParamCentered<JuliaMomentaryButton>(mm2px(Vec(71.888, 13.843)), module, Julia::BUTTON_INIT_PARAM));
		addParam(createParamCentered<JuliaToggleButton>(mm2px(Vec(8.637, 93.099)), module, Julia::BUTTON_OPT_PARAM));
		
		addParam(createParamCentered<JuliaKnob>(mm2px(Vec(8.214, 17.046)), module, Julia::KNOB_LENGTH_GATE_PARAM));
		addParam(createParamCentered<JuliaKnob>(mm2px(Vec(47.37, 22.115)), module, Julia::KNOB_BASE_PARAM));
		addParam(createParamCentered<JuliaKnob>(mm2px(Vec(27.836, 24.523)), module, Julia::KNOB_X_RADIUS_PARAM));
		addParam(createParamCentered<JuliaKnob>(mm2px(Vec(8.214, 38.193)), module, Julia::KNOB_ORDER_SHIFT_PARAM));
		addParam(createParamCentered<JuliaKnob>(mm2px(Vec(55.77, 39.737)), module, Julia::KNOB_Α_PARAM));
		addParam(createParamCentered<JuliaKnob>(mm2px(Vec(27.836, 45.67)), module, Julia::KNOB_Y_PARAM));
		addParam(createParamCentered<JuliaKnob>(mm2px(Vec(47.37, 57.359)), module, Julia::KNOB_Β_PARAM));
		addParam(createParamCentered<JuliaKnob>(mm2px(Vec(8.214, 59.339)), module, Julia::KNOB_WIDTH_PARAM));
		addParam(createParamCentered<JuliaKnob>(mm2px(Vec(27.836, 66.816)), module, Julia::KNOB_ZOOM_PARAM));
		addParam(createParamCentered<JuliaKnob>(mm2px(Vec(55.77, 74.981)), module, Julia::KNOB_C_PARAM));
		addParam(createParamCentered<JuliaKnob>(mm2px(Vec(8.214, 80.486)), module, Julia::KNOB_SPEED_CLDIV_PARAM));
		addParam(createParamCentered<JuliaKnob>(mm2px(Vec(27.836, 87.962)), module, Julia::KNOB_RESOLUTION_PARAM));
		addParam(createParamCentered<JuliaKnob>(mm2px(Vec(45.469, 89.835)), module, Julia::KNOB_TARGET_POS_PARAM));

		addInput(createInputCentered<JuliaJack>(mm2px(Vec(74.337, 24.367)), module, Julia::INPUT_BASE_INPUT));
		addInput(createInputCentered<JuliaJack>(mm2px(Vec(74.337, 37.866)), module, Julia::INPUT_Α_INPUT));
		addInput(createInputCentered<JuliaJack>(mm2px(Vec(74.337, 51.364)), module, Julia::INPUT_Β_INPUT));
		addInput(createInputCentered<JuliaJack>(mm2px(Vec(74.337, 64.862)), module, Julia::INPUT_C_INPUT));
		addInput(createInputCentered<JuliaJack>(mm2px(Vec(74.337, 78.361)), module, Julia::INPUT_RESET_INPUT));
		addInput(createInputCentered<JuliaJack>(mm2px(Vec(61.807, 91.859)), module, Julia::INPUT_TARGET_POSITION_INPUT));
		addInput(createInputCentered<JuliaJack>(mm2px(Vec(74.337, 91.859)), module, Julia::INPUT_CLOCK_INPUT));

		addOutput(createOutputCentered<JuliaJack>(mm2px(Vec(11.818, 110.664)), module, Julia::OUTPUT_OUTΑ_OUTPUT));
		addOutput(createOutputCentered<JuliaJack>(mm2px(Vec(25.869, 110.664)), module, Julia::OUTPUT_OUTΒ_OUTPUT));
		addOutput(createOutputCentered<JuliaJack>(mm2px(Vec(40.415, 110.664)), module, Julia::OUTPUT_GATEΑ_OUTPUT));
		addOutput(createOutputCentered<JuliaJack>(mm2px(Vec(54.961, 110.664)), module, Julia::OUTPUT_GATEΒ_OUTPUT));
		addOutput(createOutputCentered<JuliaJack>(mm2px(Vec(69.462, 110.664)), module, Julia::OUTPUT_CLOCK_OUT_OUTPUT));

		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(18.196, 17.834)), module, Julia::LED_MAX_LENGTH_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(57.696, 18.903)), module, Julia::LED_LATCH_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(67.116, 18.903)), module, Julia::LED_INIT_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(18.196, 27.854)), module, Julia::LED_X_RADIUS_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(18.196, 37.874)), module, Julia::LED_ORDER_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(18.196, 47.894)), module, Julia::LED_Y_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(18.196, 57.913)), module, Julia::LED_WIDTH_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(18.196, 67.933)), module, Julia::LED_ZOOM_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(18.196, 77.953)), module, Julia::LED_SPEED_CLDIV_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(18.196, 87.973)), module, Julia::LED_RESOLUTION_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(14.591, 93.194)), module, Julia::LED_OPT_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(11.818, 102.567)), module, Julia::LED_OUTΑ_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(25.869, 102.567)), module, Julia::LED_OUTΒ_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(40.415, 102.567)), module, Julia::LED_GATEΑ_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(54.961, 102.567)), module, Julia::LED_GATEΒ_LIGHT));
		addChild(createLightCentered<MediumLight<RedGreenBlueLight>>(mm2px(Vec(69.462, 102.567)), module, Julia::LED_CLOCK_OUT_LIGHT));
	}
};


Model* modelJulia = createModel<Julia, JuliaWidget>("julia");
