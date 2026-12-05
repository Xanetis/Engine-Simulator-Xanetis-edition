#ifndef ATG_ENGINE_SIM_LABELED_GAUGE_H
#define ATG_ENGINE_SIM_LABELED_GAUGE_H

#include "ui_element.h"

#include "gauge.h"

#include <string>

class LabeledGauge : public UiElement {
    public:
        LabeledGauge();
        virtual ~LabeledGauge();

        virtual void initialize(EngineSimApplication *app);
        virtual void destroy();

        virtual void update(float dt);
        virtual void render();

        Gauge *m_gauge;
        std::string m_title;

        int m_precision;
        bool m_spaceBeforeUnit;
        std::string m_unit;

        // The gauge scale is integer; for fractional units (e.g. 0.1 bar steps) the
        // gauge runs in scaled units and the readout multiplies back by this.
        double m_readoutScale = 1.0;

        float m_margin = 10.0f;
        float m_needleInnerRadius = 0.1f;
        float m_needleOuterRadius = 0.7f;
};

#endif /* ATG_ENGINE_SIM_LABELED_GAUGE_H */
