/*---------------------------------------------------------------------------*/

#include "interfacialFourierPhaseChange.H"
#include "cutCellIso.H"
#include "volPointInterpolation.H"
#include "fvmSup.H"
#include "fvcGrad.H"
#include "fvcSmooth.H"
#include "fvcAverage.H"
#include "fvcSurfaceIntegrate.H"
#include "surfaceInterpolate.H"
#include "fvcVolumeIntegrate.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialFourierPhaseChange::interfacialFourierPhaseChange
(
    const twoPhaseMixtureThermo& mixture
)
:
    mesh_(mixture.T().mesh()),
    mixture_(mixture),
    dict_
    (
        IOobject
        (
            "phaseChangeProperties",
            mesh_.time().constant(),
            mesh_,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    ),
    active_(dict_.getOrDefault<Switch>("phaseChange", true)),
    Cint_(dict_.getOrDefault<scalar>("Cint", 1.0)),
    maxPhaseChangeCo_(dict_.getOrDefault<scalar>("maxPhaseChangeCo", 0.2)),
    spread_(dict_.getOrDefault<scalar>("spread", 3.0)),
    saturation_(nullptr),
    Tsat_
    (
        IOobject
        (
            "Tsat",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimTemperature, Zero)
    ),
    interfaceArea_
    (
        IOobject
        (
            "interfaceArea",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimless/dimLength, Zero)
    ),
    htc_
    (
        IOobject
        (
            "interfaceHTC",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimPower/dimVolume/dimTemperature, Zero)
    ),
    hfg_
    (
        IOobject
        (
            "hfg",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimEnergy/dimMass, Zero)
    ),
    Kfg_
    (
        IOobject
        (
            "Kfg",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimEnergy/dimMass, Zero)
    ),
    mDot_
    (
        IOobject
        (
            "mDot",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimDensity/dimTime, Zero)
    ),
    mDoteSpread_
    (
        IOobject
        (
            "mDoteSpread",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimDensity/dimTime, Zero)
    ),
    mDotcSpread_
    (
        IOobject
        (
            "mDotcSpread",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimDensity/dimTime, Zero)
    ),
    mDot1_
    (
        IOobject
        (
            "mDot.liquid",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimDensity/dimTime, Zero)
    ),
    mDot2_
    (
        IOobject
        (
            "mDot.gas",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimDensity/dimTime, Zero)
    )
{
    saturation_ =
        saturationModel::New(dict_.subDict("saturationModel"), mesh_);

    Info<< "Interfacial phase change: conduction-limited (Fourier)" << nl
        << "    active            : " << active_ << nl
        << "    Cint              : " << Cint_ << nl
        << "    maxPhaseChangeCo  : " << maxPhaseChangeCo_ << nl
        << "    source spread     : " << spread_ << nl
        << "    saturation model  : "
        << dict_.subDict("saturationModel").get<word>("type") << endl;
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::interfacialFourierPhaseChange::updateInterfaceArea()
{
    // Geometric interfacial area density from the alpha1 = 0.5 iso-surface.
    scalarField ap
    (
        volPointInterpolation::New(mesh_).interpolate(mixture_.alpha1())
    );

    cutCellIso cutCell(mesh_, ap);

    forAll(interfaceArea_, celli)
    {
        interfaceArea_[celli] = 0;

        const label status = cutCell.calcSubCell(celli, 0.5);

        if (status == 0)  // cell is cut by the interface
        {
            interfaceArea_[celli] = mag(cutCell.faceArea())/mesh_.V()[celli];
        }
    }

    interfaceArea_.correctBoundaryConditions();
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::interfacialFourierPhaseChange::correct
(
    const volScalarField& kappaEff
)
{
    const volScalarField& p = mixture_.p();
    const volScalarField& T = mixture_.T();

    Tsat_ = saturation_->Tsat(p);

    // Latent heat from the thermo packages themselves, at the local T,
    // so h_fg is whatever the two thermophysicalProperties files say it is.
    hfg_ = mixture_.thermo2().he(p, T) - mixture_.thermo1().he(p, T);

    // Reference latent coefficient, reported only.  The temperature
    // equation is solved in the bounded non-conservative form
    //   rhoCp DT/Dt = ... - h_fg mDot,
    // for which the latent sink is simply the interfacial heat flux
    //   h_fg * mDot = htc*(T - Tsat),
    // so h_fg cancels out of TSource entirely (see TSource below).
    Kfg_ =
        hfg_
      - (mixture_.thermo2().Cp() - mixture_.thermo1().Cp())*T;

    if (!active_)
    {
        htc_ == dimensionedScalar(htc_.dimensions(), Zero);
        mDot_ == dimensionedScalar(mDot_.dimensions(), Zero);
        return;
    }

    updateInterfaceArea();

    // a_i = 1/L_n for a plane cut, so 2*kappaEff/L_n * a_i = 2*kappaEff*a_i^2
    htc_ = Cint_*2.0*kappaEff*sqr(interfaceArea_);
}


Foam::tmp<Foam::fvScalarMatrix>
Foam::interfacialFourierPhaseChange::TSource(volScalarField& T) const
{
    auto tSource = tmp<fvScalarMatrix>::New(T, dimPower);

    if (!active_)
    {
        return tSource;
    }

    // The energy equation is solved in the bounded non-conservative form
    //     rhoCp DT/Dt = div(kappaEff grad T) + pWork - h_fg*mDot,
    // and  h_fg*mDot = htc*(T - Tsat)  by construction, so the sink is
    // exactly the interfacial heat flux and h_fg does not appear:
    //     TSource = htc*(Tsat - T),  implicit in T.
    //
    // NOTE (corrected 2026-09-16): htc is NOT large enough to pin the
    // interfacial cells to Tsat(p).  htc*V = 2 kappa_cut A/dn is only ~1.5x
    // the face conductance kappa_face A/dn that it competes with, so the cut
    // cell settles ~39 % of the way from the neighbour temperature towards
    // Tsat and mDot is a SERIES combination of this closure and the resolved
    // Fourier flux, not the resolved flux alone.  Cint slides that split:
    // Cint = 1 delivers ~61 % of the Dirichlet limit, Cint = 10 delivers 94 %.
    tSource.ref() = htc_*Tsat_ - fvm::Sp(htc_, T);

    return tSource;
}


void Foam::interfacialFourierPhaseChange::updateMDot(const volScalarField& T)
{
    if (!active_)
    {
        return;
    }

    const volScalarField& alpha1 = mixture_.alpha1();
    const volScalarField& alpha2 = mixture_.alpha2();

    const dimensionedScalar hfgSmall(hfg_.dimensions(), SMALL);

    mDot_ = htc_*(T - Tsat_)/max(hfg_, hfgSmall);

    // Start-up guard.  The cut-cell layer generally holds only one of the two
    // phases, so the cap is taken against the phase content of the cell OR of
    // its face neighbours (one averaging pass) -- capping on the cell's own
    // alpha alone would zero the transfer outright on a sharp interface.
    {
        const dimensionedScalar deltaT(dimTime, mesh_.time().deltaTValue());

        const volScalarField a1n
        (
            max(alpha1, fvc::average(fvc::interpolate(alpha1)))
        );
        const volScalarField a2n
        (
            max(alpha2, fvc::average(fvc::interpolate(alpha2)))
        );

        const volScalarField mDotEvapMax
        (
            maxPhaseChangeCo_*a1n*mixture_.thermo1().rho()/deltaT
        );
        const volScalarField mDotCondMax
        (
            maxPhaseChangeCo_*a2n*mixture_.thermo2().rho()/deltaT
        );

        mDot_ = min(max(mDot_, -mDotCondMax), mDotEvapMax);
    }

    // ------------------------------------------------------------------
    // Hardt & Wondra (2008) source redistribution.
    //
    // The interfacial rate lives on the alpha = 0.5 cut-cell layer, which on
    // a resolved interface contains essentially ONE phase.  Applying the
    // liquid sink there would ask MULES to take liquid out of a cell that has
    // none; MULES would clip, and the clipped mass would be created out of
    // nothing -- exactly the sealed-tank mass error this solver has to avoid.
    //
    // fvc::spreadSource diffuses the rate over ~sqrt(D) and then rescales so
    // that the liquid-side integral and the vapour-side integral are each
    // EXACTLY the original total.  Mass is therefore transferred, not created:
    // INT(mDot1) + INT(mDot2) = 0 to round-off.
    // ------------------------------------------------------------------
    const volScalarField mDote("mDote", max(mDot_, dimensionedScalar(mDot_.dimensions(), Zero)));
    const volScalarField mDotc("mDotc", max(-mDot_, dimensionedScalar(mDot_.dimensions(), Zero)));

    const dimensionedScalar D
    (
        "D",
        dimArea,
        spread_/sqr(gAverage(mesh_.nonOrthDeltaCoeffs()))
    );

    const dimensionedScalar zeroRate(mDot_.dimensions(), Zero);

    mDoteSpread_ == zeroRate;
    mDotcSpread_ == zeroRate;

    if (fvc::domainIntegrate(mDote).value() > VSMALL)
    {
        fvc::spreadSource(mDoteSpread_, mDote, alpha1, alpha2, D, 1e-3);
    }

    if (fvc::domainIntegrate(mDotc).value() > VSMALL)
    {
        fvc::spreadSource(mDotcSpread_, mDotc, alpha1, alpha2, D, 1e-3);
    }

    // spreadSource returns a field that is NEGATIVE in liquid cells and
    // POSITIVE in vapour cells, each side integrating to the input total.
    // Evaporation uses it as-is; condensation reverses it.
    mDot1_ =
        min(mDoteSpread_, zeroRate) - min(mDotcSpread_, zeroRate);

    mDot2_ =
        max(mDoteSpread_, zeroRate) - max(mDotcSpread_, zeroRate);
}


void Foam::interfacialFourierPhaseChange::info() const
{
    if (!active_)
    {
        Info<< "Phase change: inactive" << endl;
        return;
    }

    const scalar netMdot = fvc::domainIntegrate(mDot_).value();
    const scalar m1 = fvc::domainIntegrate(mDot1_).value();
    const scalar m2 = fvc::domainIntegrate(mDot2_).value();
    const scalar Ai = fvc::domainIntegrate(interfaceArea_).value();
    const scalar Qlat = fvc::domainIntegrate(Kfg_*mDot_).value();

    label nInterface = 0;
    forAll(interfaceArea_, celli)
    {
        if (interfaceArea_[celli] > SMALL) ++nInterface;
    }
    reduce(nInterface, sumOp<label>());

    Info<< "Phase change: net evaporation = " << netMdot << " kg/s"
        << ", interfacial area = " << Ai << " m2"
        << " in " << nInterface << " cells"
        << ", latent sink = " << Qlat << " W" << nl
        << "    Tsat min/max = " << min(Tsat_).value() << ' '
        << max(Tsat_).value()
        << ", h_fg min/max = " << min(hfg_).value() << ' '
        << max(hfg_).value() << " J/kg" << nl
        << "    a_i max = " << max(interfaceArea_).value() << " 1/m"
        << ", interfacial conductance max = " << max(htc_).value()
        << " W/m3/K"
        << ", mDot min/max = " << min(mDot_).value() << ' '
        << max(mDot_).value() << " kg/m3/s" << nl
        << "    spread sources: liquid = " << m1 << " kg/s"
        << ", vapour = " << m2 << " kg/s"
        << ", imbalance = " << m1 + m2 << " kg/s" << endl;
}


// ************************************************************************* //
