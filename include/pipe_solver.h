#ifndef ATG_ENGINE_SIM_PIPE_SOLVER_H
#define ATG_ENGINE_SIM_PIPE_SOLVER_H

#include <vector>

// 1D gas dynamics of an exhaust pipe (Xan & Claude).
//
// Quasi-1D Euler equations on finite volumes, MUSCL-Hancock with the MC (or van Leer)
// limiter and the HLLC Riemann solver. Wall friction from the Reynolds number (Haaland,
// laminar below 2300, semi-implicit) and wall heat transfer (Reynolds analogy + floor).
// The head end is a closed wall with a mass/enthalpy source in the first cell (the
// exhaust valves); the far end is an unflanged open end with the ambient-air radiation
// impedance Z/(rho0 c0) = R s tau / (R + s tau), tau = 0.6133 a / c0 (Levine-Schwinger
// fit), plus a 1/2 rho u^2 loss for inflow.
//
// Validated offline (workspace tool pipesolve): Sod shock tube to 0.05%, mass/energy
// conservation to 1e-13, closed-open resonances to 0.2%, open-end reflection within
// ~0.02 of Levine-Schwinger up to ~3 kHz for a 2.5" pipe.
class PipeSolver {
    public:
        // A section of the pipe with a different cross-section and/or losses (Xan & Claude):
        // a muffler chamber (area ratio > 1, acoustic damping = packing that absorbs pressure
        // waves but not the mean flow, loss coefficient = baffles/perforations), a catalytic
        // converter (linear resistance of the monolith channels).
        struct Section {
            double x0 = 0, x1 = 0;            // [m] from the head end
            double areaRatio = 1.0;           // section area / pipe area
            double acousticDamping = 0.0;     // [1/s] on (u - local mean u)
            double linearResistance = 0.0;    // [1/s] on u (Darcy-like, laminar channels)
            double lossCoefficient = 0.0;     // pressure loss zeta (x 1/2 rho u^2) over the section
            double taper = 0.03;              // [m] length of the area transition at each end
        };

        struct Parameters {
            double length = 3.0;            // [m]
            double diameter = 0.0635;       // [m]
            double dx = 0.015;              // [m] cell size
            double cfl = 0.9;
            double gamma = 1.35;            // exhaust gas
            double R = 287.0;               // [J/(kg K)]
            double ambientPressure = 101325.0;
            double ambientTemperature = 293.15;
            double wallTemperature = 450.0;
            double roughness = 0.045e-3;    // [m] (< 0: constant friction factor)
            double friction = 0.03;         // Darcy factor when roughness < 0
            double heatFloor = 10.0;        // [W/(m^2 K)]
            double radiationResistance = 1.25;
            bool jetLoss = true;
            bool mcLimiter = true;
            std::vector<Section> sections;
        };

        struct Prim { double r, u, p; };
        struct Cons { double r, m, E; };

    public:
        PipeSolver();
        ~PipeSolver();

        void initialize(const Parameters &params);

        // Advances by dt (in as many CFL-limited steps as needed) with mdotIn [kg/s] of gas
        // with specific enthalpy hIn [J/kg] entering the head end (mdotIn < 0 removes gas).
        // Returns the mean volume flux through the outlet over dt [m^3/s].
        double advance(double dt, double mdotIn, double hIn);

        double cp() const { return m_gamma * m_R / (m_gamma - 1); }
        int getCellCount() const { return m_N; }
        double getCellSize() const { return m_dx; }
        long long getStepCount() const { return m_steps; }
        double getLastMaxSpeed() const { return m_lastMaxSpeed; }
        Prim cell(int i) const { return toPrim(m_Q[2 + i]); }
        // Volume-average pressure and temperature of the first `cells` cells (head section).
        void headAverage(int cells, double &pressure, double &temperature) const;
        double getArea() const { return m_uniform ? m_area : m_Ac[2]; }   // head cell area
        double getGamma() const { return m_gamma; }
        double getGasConstant() const { return m_R; }
        // Gas taken out at the head (mdotIn < 0) comes from this many cells, by mass
        // (pipe_physics 2: the collector mirrors a head section, not a single cell).
        void setExtractionCells(int cells) { m_extractCells = cells; }
        // Test hook: overwrite a cell's state (index 0 = head cell).
        void setCell(int i, const Prim &w) { m_Q[2 + i] = toCons(w); m_wValid = false; }
        double getCellArea(int i) const { return m_uniform ? m_area : m_Ac[2 + i]; }
        double ambientDensity() const { return m_pAmb / (287.0 * m_TAmb); }

    protected:
        Cons toCons(const Prim &w) const;
        Prim toPrim(const Cons &q) const;
        Cons flux(const Prim &w) const;
        double soundSpeed(const Prim &w) const;
        Cons hllc(const Prim &L, const Prim &R, double cL, double cR) const;
        double slope(double a, double b) const;
        double frictionFactor(double Re) const;
        void buildFrictionTable();
        void updateViscosity();
        void fillGhosts(double dt);
        double maxSignalSpeed() const;
        double step(double dt, double mdotIn, double hIn);   // returns outlet volume flux

    protected:
        Parameters m_params;
        int m_N = 0;
        double m_dx = 0.015, m_area = 0, m_diameter = 0;
        double m_gamma = 1.35, m_R = 287.0;
        double m_pAmb = 101325.0, m_TAmb = 293.15;
        double m_pFloor = 100.0;

        std::vector<Cons> m_Q;    // per volume; 2..N+1 interior, 2 ghosts per side
        std::vector<Prim> m_W, m_WL, m_WR;
        std::vector<Cons> m_F;
        std::vector<double> m_C, m_mu, m_fTable;
        bool m_wValid = false;
        double m_lastMaxSpeed = 0;
        double m_radY = 0, m_radU = 0;   // open-end impedance filter state
        long long m_steps = 0;
        int m_sinceViscosity = 0;
        int m_extractCells = 1;

        // Sections (empty = uniform pipe: the original, faster code path).
        bool m_uniform = true;
        std::vector<double> m_Ac, m_Af, m_dCell, m_sigA, m_sigL, m_zeta, m_uMean;
};

#endif /* ATG_ENGINE_SIM_PIPE_SOLVER_H */
