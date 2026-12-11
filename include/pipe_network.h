#ifndef ATG_ENGINE_SIM_PIPE_NETWORK_H
#define ATG_ENGINE_SIM_PIPE_NETWORK_H

#include "pipe_solver.h"

#include <memory>
#include <vector>

// A network of exhaust pipes joined at N-way nodes (Xan & Claude): primary pipes, collectors,
// balance pipes, X/H pipes, side-branch resonators.
//
// Node model ("constant static pressure with inflow dump"): all branches share the node's
// static pressure P; a branch flowing INTO the node loses its dynamic head there (Borda),
// a branch flowing OUT of the node accelerates the gas from rest: p_i = P - rho u_i^2 / 2.
// Each branch sees the wave arriving from its pipe, p_i = J_i - Z_i u_i (u_i into the node,
// J = p + Z u of the cell next to the end, Z = rho c). The mass balance sum A_i rho_i u_i = 0
// is solved for P (bracketed Illinois, monotone), then the outflowing branches are scaled so
// that mass goes through exactly; they carry the mass-weighted stagnation enthalpy of the
// inflowing branches, so energy goes through exactly as well.
class PipeNetwork {
    public:
        PipeNetwork();
        ~PipeNetwork();

        // Pipes: their Parameters.head / .tail say what each end is (Inlet, Outlet, Closed,
        // External = connected to a node).
        int addPipe(const PipeSolver::Parameters &params);
        int addNode();
        void connect(int node, int pipe, bool head);
        // Collector node: pipes ending at the node (tails) flow along one axis into the single
        // pipe starting there (head), e.g. primaries into a collector. Solved with the axial
        // momentum balance (sum (p + rho u^2) A upstream = downstream), which carries the
        // jets' momentum on and gives the ejector effect between primaries; for one pipe on
        // each side it is the Borda-Carnot expansion. Other nodes (tees, balance pipes, side
        // branches) use the common-pressure model.
        void setCollector(int node, bool collector) { m_nodes[node].collector = collector; }

        void initialize();

        // Advances by dt. mdotIn / hIn: per pipe (used for pipes whose head is an Inlet).
        // Returns the total outlet volume flux [m^3/s]; outletFlux(i) gives each pipe's own.
        double advance(double dt, const double *mdotIn, const double *hIn);

        int getPipeCount() const { return (int)m_pipes.size(); }
        PipeSolver &pipe(int i) { return *m_pipes[i]; }
        const PipeSolver &pipe(int i) const { return *m_pipes[i]; }
        double outletFlux(int i) const { return m_outletFlux[i]; }
        long long getStepCount() const { return m_steps; }
        int getCellCount() const;

    protected:
        struct Branch { int pipe; bool head; };
        struct Node { std::vector<Branch> branches; bool collector = false; };

        void solveNode(const Node &node);

        std::vector<std::unique_ptr<PipeSolver>> m_pipes;
        std::vector<Node> m_nodes;
        std::vector<double> m_outletFlux, m_outletAccum;
        long long m_steps = 0;
};

#endif /* ATG_ENGINE_SIM_PIPE_NETWORK_H */
