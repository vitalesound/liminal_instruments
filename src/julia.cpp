#include "plugin.hpp"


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
		LED_MAX_LENGTH_LIGHT,
		LED_LATCH_LIGHT,
		LED_INIT_LIGHT,
		LED_X_RADIUS_LIGHT,
		LED_ORDER_LIGHT,
		LED_Y_LIGHT,
		LED_WIDTH_LIGHT,
		LED_ZOOM_LIGHT,
		LED_SPEED_CLDIV_LIGHT,
		LED_RESOLUTION_LIGHT,
		LED_OPT_LIGHT,
		LED_OUTΑ_LIGHT,
		LED_OUTΒ_LIGHT,
		LED_GATEΑ_LIGHT,
		LED_GATEΒ_LIGHT,
		LED_CLOCK_OUT_LIGHT,
		LIGHTS_LEN
	};

	Julia() {
		config(PARAMS_LEN, INPUTS_LEN, OUTPUTS_LEN, LIGHTS_LEN);
		configParam(BUTTON_LATCH_PARAM, 0.f, 1.f, 0.f, "");
		configParam(BUTTON_INIT_PARAM, 0.f, 1.f, 0.f, "");
		configParam(KNOB_LENGTH_GATE_PARAM, 0.f, 1.f, 0.f, "");
		configParam(KNOB_BASE_PARAM, 0.f, 1.f, 0.f, "");
		configParam(KNOB_X_RADIUS_PARAM, 0.f, 1.f, 0.f, "");
		configParam(KNOB_ORDER_SHIFT_PARAM, 0.f, 1.f, 0.f, "");
		configParam(KNOB_Α_PARAM, 0.f, 1.f, 0.f, "");
		configParam(KNOB_Y_PARAM, 0.f, 1.f, 0.f, "");
		configParam(KNOB_Β_PARAM, 0.f, 1.f, 0.f, "");
		configParam(KNOB_WIDTH_PARAM, 0.f, 1.f, 0.f, "");
		configParam(KNOB_ZOOM_PARAM, 0.f, 1.f, 0.f, "");
		configParam(KNOB_C_PARAM, 0.f, 1.f, 0.f, "");
		configParam(KNOB_SPEED_CLDIV_PARAM, 0.f, 1.f, 0.f, "");
		configParam(KNOB_RESOLUTION_PARAM, 0.f, 1.f, 0.f, "");
		configParam(KNOB_TARGET_POS_PARAM, 0.f, 1.f, 0.f, "");
		configParam(BUTTON_OPT_PARAM, 0.f, 1.f, 0.f, "");
		configInput(INPUT_BASE_INPUT, "");
		configInput(INPUT_Α_INPUT, "");
		configInput(INPUT_Β_INPUT, "");
		configInput(INPUT_C_INPUT, "");
		configInput(INPUT_RESET_INPUT, "");
		configInput(INPUT_TARGET_POSITION_INPUT, "");
		configInput(INPUT_CLOCK_INPUT, "");
		configOutput(OUTPUT_OUTΑ_OUTPUT, "");
		configOutput(OUTPUT_OUTΒ_OUTPUT, "");
		configOutput(OUTPUT_GATEΑ_OUTPUT, "");
		configOutput(OUTPUT_GATEΒ_OUTPUT, "");
		configOutput(OUTPUT_CLOCK_OUT_OUTPUT, "");
	}

	void process(const ProcessArgs& args) override {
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

		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(18.196, 17.834)), module, Julia::LED_MAX_LENGTH_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(57.696, 18.903)), module, Julia::LED_LATCH_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(67.116, 18.903)), module, Julia::LED_INIT_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(18.196, 27.854)), module, Julia::LED_X_RADIUS_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(18.196, 37.874)), module, Julia::LED_ORDER_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(18.196, 47.894)), module, Julia::LED_Y_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(18.196, 57.913)), module, Julia::LED_WIDTH_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(18.196, 67.933)), module, Julia::LED_ZOOM_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(18.196, 77.953)), module, Julia::LED_SPEED_CLDIV_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(18.196, 87.973)), module, Julia::LED_RESOLUTION_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(14.591, 93.194)), module, Julia::LED_OPT_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(11.818, 102.567)), module, Julia::LED_OUTΑ_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(25.869, 102.567)), module, Julia::LED_OUTΒ_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(40.415, 102.567)), module, Julia::LED_GATEΑ_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(54.961, 102.567)), module, Julia::LED_GATEΒ_LIGHT));
		addChild(createLightCentered<MediumLight<RedLight>>(mm2px(Vec(69.462, 102.567)), module, Julia::LED_CLOCK_OUT_LIGHT));
	}
};


Model* modelJulia = createModel<Julia, JuliaWidget>("julia");