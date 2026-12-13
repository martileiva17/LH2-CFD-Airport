/*---------------------------------------------------------------------------*\
Class
    Foam::interfacialFourierPhaseChange

Description
    Conduction-limited ("Fourier") interfacial phase-change closure for a
    VOF (interface-capturing) two-phase compressible mixture.

    The interface is assumed to be at the local saturation temperature
    Tsat(p), taken from a runTime-selectable saturationModel (Antoine for the
    LN2 tank).  The mass transfer rate follows from the interfacial energy
    jump condition

        mDot'' h_fg = ( q_vapour'' + q_liquid'' )

    with EACH side's flux taken from the RESOLVED normal temperature gradient
    evaluated as a one-sided difference between the cell value and the
    saturated interface,

        q'' = -k dT/dn |_interface  ~  k (T_cell - Tsat) / (L_n/2)

    so that, per unit volume,

        mDot''' = a_i * ( 2 kappaEff / L_n ) * (T - Tsat) / h_fg
                = 2 kappaEff a_i^2 (T - Tsat) / h_fg          [kg/m^3/s]

    because for a plane cut of a cell the interfacial area density a_i is the
    reciprocal of the cell extent normal to the interface, a_i = 1/L_n.
    a_i is obtained geometrically (cutCellIso), NOT from |grad(alpha)| and NOT
    from a dispersed-sphere 6*alpha/d closure.

    kappaEff is the local phase-weighted (mixture) conductivity, so the liquid
    side automatically conducts with k_l and the vapour side with k_v, and the
    coefficient contains no parameter fitted to data.

    It is NOT, however, the conduction limit at Cint = 1, and the interface
    cells are NOT pinned to Tsat.  Corrected 2026-09-16 (see
    Seo/final/reports/2026-09-16_phase_change_closure.md): for a plane cut
    htc*V = 2 kappa_cut A/dn while the face conductance to the neighbour is
    kappa_face A/dn, so their ratio is only R = 2 kappa_cut/kappa_face ~ 1.5.
    The closure therefore holds ~39 % of the LOCAL resistance, Cint = 1 sits at
    ~61 % of the Dirichlet/Fourier limit, and the evaporating cut cells carry
    a real superheat (measured +0.05 .. +0.43 K, mDot-weighted +0.226 K, on
    iso2d/SA_U060).  The Dirichlet limit is approached as Cint -> inf (or under
    interface-band refinement, since h = 2 kappaEff/L_n), and the entire span
    from Cint = 1 to Cint = inf is a factor x1.65 on the interfacial flux.

    In Fernandes et al. (2026) terms this is the Modified Energy Jump (MeJ)
    closure, mDot = h (T - Tsat)/L, with h derived from the mesh rather than
    prescribed -- not a Lee model, which uses an arbitrary beta*alpha*rho/Tsat.
    Linearising Schrage about the local state makes the measured
    h = 1212 W/m2/K equivalent to an accommodation coefficient sigma ~ 1.8e-4.

    Sign convention: mDot > 0 is EVAPORATION (phase1 -> phase2), so phase1
    must be the liquid and phase2 the vapour.

\*---------------------------------------------------------------------------*/

#ifndef interfacialFourierPhaseChange_H
#define interfacialFourierPhaseChange_H

#include "twoPhaseMixtureThermo.H"
#include "saturationModel.H"
#include "fvScalarMatrix.H"
#include "IOdictionary.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class interfacialFourierPhaseChange Declaration
\*---------------------------------------------------------------------------*/

class interfacialFourierPhaseChange
{
    // Private data

        const fvMesh& mesh_;

        //- The VOF mixture (alpha1 = liquid, alpha2 = vapour)
        const twoPhaseMixtureThermo& mixture_;

        //- Model dictionary (constant/<region>/phaseChangeProperties)
        IOdictionary dict_;

        //- On/off
        Switch active_;

        //- Multiplier on the interfacial (half-cell Fourier) conductance.
        //  1 is NOT the pure conduction limit -- it is ~61 % of it, because
        //  htc*V is only ~1.5x the face conductance it competes with.  The
        //  knob is nearly insensitive upward (x1.65 ceiling; Cint 3 -> 0.82,
        //  10 -> 0.94, inf -> 1.00 of the limit) and very sensitive downward.
        scalar Cint_;

        //- Fraction of the cell phase mass allowed to transfer per timestep
        scalar maxPhaseChangeCo_;

        //- Hardt-Wondra source-spreading length, in units of the mean cell
        //  spacing squared.  The interfacial energy sink stays on the
        //  interface; only the MASS sources are spread, so that the liquid
        //  sink lands in liquid cells and the vapour source in vapour cells.
        //  Without this the source falls in the single cut-cell layer, which
        //  on a resolved interface contains only ONE of the two phases, and
        //  MULES then clips alpha and destroys the mass balance.
        scalar spread_;

        //- Saturation model (Antoine for LN2)
        autoPtr<saturationModel> saturation_;

        //- Saturation temperature [K]
        volScalarField Tsat_;

        //- Geometric interfacial area density [1/m]
        volScalarField interfaceArea_;

        //- Interfacial conductance a_i*2*kappaEff/L_n [W/m^3/K]
        volScalarField htc_;

        //- Latent heat h2 - h1 at the local T [J/kg]
        volScalarField hfg_;

        //- Reference latent coefficient (h2 - h1) - (Cp2 - Cp1)*T [J/kg].
        //  Reported only.  It is what the latent sink would have to be if the
        //  temperature equation were written in the purely conservative form
        //  ddt(rhoCp T) + div(rhoCpPhi T); that form is unbounded across the
        //  340:1 rhoCp jump at this interface, so the solver uses the
        //  non-conservative form instead and the sink reduces to the
        //  interfacial heat flux htc*(T - Tsat), with h_fg cancelling.
        volScalarField Kfg_;

        //- Net interfacial rate, +ve = liquid -> vapour [kg/m^3/s].
        //  Lives on the cut-cell layer; drives the energy sink.
        volScalarField mDot_;

        //- Spread evaporation source: -ve in liquid cells, +ve in vapour
        //  cells, each side integrating to the same total as mDot_ > 0
        volScalarField mDoteSpread_;

        //- Spread condensation source: -ve in liquid cells, +ve in vapour
        //  cells, each side integrating to the total of mDot_ < 0
        volScalarField mDotcSpread_;

        //- Mass source for phase 1 (liquid) [kg/m^3/s]
        volScalarField mDot1_;

        //- Mass source for phase 2 (vapour) [kg/m^3/s], = -mDot1_ in integral
        volScalarField mDot2_;


    // Private Member Functions

        //- Update the geometric interfacial area density
        void updateInterfaceArea();


public:

    // Constructors

        interfacialFourierPhaseChange
        (
            const twoPhaseMixtureThermo& mixture
        );


    //- Destructor
    ~interfacialFourierPhaseChange() = default;


    // Member Functions

        bool active() const noexcept { return bool(active_); }

        const volScalarField& Tsat() const noexcept { return Tsat_; }
        const volScalarField& interfaceArea() const noexcept
        {
            return interfaceArea_;
        }
        const volScalarField& mDot() const noexcept { return mDot_; }

        //- Mass source for phase 1 (liquid), spread onto the liquid side
        const volScalarField& mDot1() const noexcept { return mDot1_; }

        //- Mass source for phase 2 (vapour), spread onto the vapour side
        const volScalarField& mDot2() const noexcept { return mDot2_; }
        const volScalarField& hfg() const noexcept { return hfg_; }
        const volScalarField& Kfg() const noexcept { return Kfg_; }
        const volScalarField& htc() const noexcept { return htc_; }

        //- Update Tsat, a_i, h_fg and the interfacial conductance.
        //  kappaEff is the effective mixture conductivity used in the
        //  energy equation, so the closure is exactly consistent with the
        //  conduction operator that feeds it.
        void correct(const volScalarField& kappaEff);

        //- Implicit source for the temperature equation
        //     ddt(rhoCp,T) + div(rhoCpPhi,T)
        //       - Sp(ddt(rhoCp) + div(rhoCpPhi), T) - lap(kappaEff,T)
        //         = ... + TSource
        //  equal to -h_fg*mDot = -htc*(T - Tsat), treated implicitly in T.
        tmp<fvScalarMatrix> TSource(volScalarField& T) const;

        //- Recompute mDot from the solved temperature field.  Called straight
        //  after the T solve so that the energy actually removed by TSource
        //  and the mass actually transferred are the same number.
        void updateMDot(const volScalarField& T);

        //- Report
        void info() const;
};


} // End namespace Foam

#endif

// ************************************************************************* //
