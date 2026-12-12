#ifndef ATG_ENGINE_SIM_PIPE_SOLVER_H
#define ATG_ENGINE_SIM_PIPE_SOLVER_H

#include <vector>

// 1D gas dynamics of an exhaust pipe (Xan & Claude).
//
// Euler equations on finite volumes, MUSCL-Hancock with the MC (or van Leer) limiter and
// the HLLC Riemann solver. Wall friction from the Reynolds number (Haaland, laminar below
// 2300, semi-implicit) and wall heat transfer (Reynolds analogy + floor).
// The head end is a closed wall with a mass/enthalpy source in the first cell (the exhaust
// valves); the far end is an unflanged open end with the ambient-air radiation impedance
// Z/(rho0 c0) = R s tau / (R + s tau), tau = 0.6133 a / c0 (Levine-Schwinger fit), plus a
// 1/2 rho u^2 loss for inflow.
//
// The pipe is a chain of uniform segments (a muffler chamber, a catalytic converter, ...)
// joined by junctions. A junction is solved from the waves arriving from both sides
// (characteristics p +- rho c u), with equal pressure, the same mass flow on both sides
// and the upstream stagnation enthalpy; its fluxes are set directly. (Area steps inside one
// finite-volume grid were tried first: the Riemann solver treats the velocity jump as a
// shock and a 1:4 step lost ~2/3 of the wave energy.)
//
// Validated offline (workspace tools pipesolve and pipetest): Sod shock tube to 0.05%,
// mass/energy conservation to 1e-13, closed-open resonances to 0.2%, open-end reflection
// within ~0.02 of Levine-Schwinger up to ~3 kHz for a 2.5" pipe.
class PipeSolver {
    public:
        // A section of the pipe with a different cross-section and/or losses: a muffler
        // chamber (area ratio > 1; acoustic damping = packing that absorbs pressure waves but
        // not the mean flow; loss coefficient = baffles/perforations), a catalytic converter
        // (linear resistance of the monolith channels). Sections must not overlap.
        struct Section {
            double x0 = 0, x1 = 0;            // [m] from the head end
            double areaRatio = 1.0;           // section area / pipe area
            double acousticDamping = 0.0;     // [1/s] on (u - local mean u)
            double linearResistance = 0.0;    // [1/s] on u (Darcy-like, laminar channels)
            double lossCoefficient = 0.0;     // pressure loss zeta (x 1/2 rho u^2) over the section
            double taper = 0.0;               // unused (kept for compatibility)
        };

        // What a pipe end is connected to. External = set by a PipeNetwork node every step.
        enum class End { Inlet, Outlet, Closed, External };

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
            End head = End::Inlet;          // the head end (x = 0)
            End tail = End::Outlet;         // the far end (x = length)
        };

        struct Prim { double r, u, p; };
        struct Cons { double r, m, E; };

        // State next to a pipe end, as seen from a node (velocity positive INTO the node).
        struct EndState { double r, p, uIn, c, area; };

    public:
        PipeSolver();
        ~PipeSolver();

        void initialize(const Parameters &params);

        // Advances by dt (in as many CFL-limited steps as needed) with mdotIn [kg/s] of gas
        // with specific enthalpy hIn [J/kg] entering the head end (mdotIn < 0 removes gas).
        // Returns the mean volume flux through the outlet over dt [m^3/s].
        double advance(double dt, double mdotIn, double hIn);

        // Network stepping (PipeNetwork): prepareAdvance() once per advance, then per step
        // beginStep() on every pipe, the nodes set External ends with setEnd(), then
        // finishStep() returns the outlet volume flux [m^3/s] (0 if the tail is not an outlet).
        void prepareAdvance();
        double maxStableDt() const;          // CFL limit for the next step
        void beginStep(double dt);
        EndState endState(bool head) const;
        // ghost: state at the end, velocity along the pipe (+ = toward the tail);
        // flux: flux per area through the end face, along the pipe.
        void setEnd(bool head, const Prim &ghost, const Cons &flux);
        double finishStep(double dt, double mdotIn, double hIn);
        double getEndArea(bool head) const { return head ? m_seg.front().area : m_seg.back().area; }
        const Parameters &getParameters() const { return m_params; }

        double cp() const { return m_gamma * m_R / (m_gamma - 1); }
        int getCellCount() const;
        double getCellSize() const { return m_params.dx; }
        long long getStepCount() const { return m_steps; }
        double getLastMaxSpeed() const { return m_lastMaxSpeed; }
        int getSegmentCount() const { return (int)m_seg.size(); }
        // Cell i counted along the whole pipe from the head (0 = head cell).
        Prim cell(int i) const;
        // Volume-average pressure and mass-weighted temperature of the first `cells` cells.
        void headAverage(int cells, double &pressure, double &temperature) const;
        double getArea() const { return m_seg.front().area; }        // head segment area
        double getGamma() const { return m_gamma; }
        double getGasConstant() const { return m_R; }
        // Gas taken out at the head (mdotIn < 0) comes from this many head cells, by mass.
        void setExtractionCells(int cells) { m_extractCells = cells; }
        // Test hook: overwrite a cell's state (index along the whole pipe, 0 = head cell).
        void setCell(int i, const Prim &w);
        double getCellArea(int i) const;
        double ambientDensity() const { return m_pAmb / (287.0 * m_TAmb); }

        // Outlet end in a varying surrounding (Xan & Claude, intake runners: the open end sits in
        // the plenum): set its pressure and temperature before each step.
        void setAmbient(double pressure, double temperature) { m_pAmb = pressure; m_TAmb = temperature; }
        // Mass [kg] and total energy [J] that left through the outlet end since the last call
        // (negative = drawn in from the surrounding), reset on reading.
        double takeOutletMass() { const double m = m_outMass; m_outMass = 0; return m; }
        double takeOutletEnergy() { const double e = m_outEnergy; m_outEnergy = 0; return e; }

        // Stage timers for the real-time study (pipetest bench): 0 begin (boundaries, junctions),
        // 1 reconstruction, 2 Riemann fluxes, 3 update + head source, 4 friction/heat/primitives,
        // 5 viscosity refresh [s]. Off unless s_stageProf is set.
        static bool s_stageProf;
        static double s_stageTime[6];

        // AVX2 path for the face reconstruction and the HLLC fluxes (Xan & Claude, 2d): same
        // arithmetic in the same order as the scalar code, 4 faces at a time. On by default when
        // the CPU has AVX2; the scalar path stays as the reference and the fallback.
        static bool s_simd;
        // Reconstruction and HLLC fluxes in single precision, 8 faces at a time (AVX2 only; the
        // state stays double, so mass and energy stay conserved exactly). ESPIPEF32=0 disables.
        static bool s_f32;
        static bool cpuHasAvx2();
        double totalMass() const;
        double totalEnergy() const;

    protected:
        struct Segment {
            int N = 0;
            double x0 = 0, dx = 0.015, area = 0, diameter = 0;
            double sigA = 0, sigL = 0, zetaPerLength = 0;
            std::vector<Cons> Q;         // per volume; 2..N+1 interior, 2 ghosts per side
            std::vector<Prim> W, WL, WR;
            std::vector<Cons> F;         // F[i] = flux per area between cell i and i+1
            std::vector<double> C, mu, uMean, IR;     // mu holds 1/viscosity; IR = 1/density (interior)
            bool wValid = false;
            // Single-precision copy of the primitives (r, u, p, c, 1/r) for the f32 kernels; valid
            // for the interior cells when fValid (the end cells also have exact doubles in W, C, IR).
            std::vector<float> fr, fu, fp, fc, fir;
            bool fValid = false;
            bool leftSet = false, rightSet = false;   // boundary face fluxes set by a junction
            Cons leftFlux{ 0, 0, 0 }, rightFlux{ 0, 0, 0 };
        };

        Cons toCons(const Prim &w) const;
        Prim toPrim(const Cons &q) const;
        Cons flux(const Prim &w) const;
        double soundSpeed(const Prim &w) const;
        Cons hllc(const Prim &L, const Prim &R, double cL, double cR) const;
        void reconstructAndFluxSimd(Segment &s, double kk);
        void reconstructAndFluxF32(Segment &s, double kk);
        int frictionF32(Segment &s, double dt, int i0, double &smax);
        std::vector<float> m_fTableF;
        int frictionSimd(Segment &s, double dt, int i0, double &smax);
        // Scratch for the AVX2 path (struct of arrays).
        std::vector<double> m_sr, m_su, m_sp, m_sc, m_sir, m_lr, m_lu, m_lp, m_rr, m_ru, m_rp;
        std::vector<float> m_f[14];   // single-precision scratch (see reconstructAndFluxF32)
        double slope(double a, double b) const;
        double frictionFactor(double Re) const;
        void buildFrictionTable();
        void updateViscosity();
        void refreshPrimitives(Segment &s);
        void headBoundary(Segment &s);
        void outletBoundary(Segment &s, double dt);
        void junction(Segment &a, Segment &b);
        double maxSignalSpeed() const;
        double step(double dt, double mdotIn, double hIn);   // returns outlet volume flux
        void closedEnd(Segment &s, bool head);
        bool locate(int i, int &segment, int &local) const;

    protected:
        Parameters m_params;
        double m_gamma = 1.35, m_R = 287.0;
        double m_pAmb = 101325.0, m_TAmb = 293.15;
        double m_outMass = 0, m_outEnergy = 0;
        double m_pFloor = 100.0;
        double m_baseDiameter = 0.0635;

        std::vector<Segment> m_seg;
        std::vector<double> m_fTable;
        double m_lastMaxSpeed = 0;
        double m_radY = 0, m_radU = 0;   // open-end impedance filter state
        long long m_steps = 0;
        int m_sinceViscosity = 0;
        int m_extractCells = 1;
};

#endif /* ATG_ENGINE_SIM_PIPE_SOLVER_H */
