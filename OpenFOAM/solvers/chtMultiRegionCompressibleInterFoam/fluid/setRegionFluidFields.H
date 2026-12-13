    twoPhaseMixtureThermo& mixture = mixtureFluid[i];

    volScalarField& alpha1(mixture.alpha1());
    volScalarField& alpha2(mixture.alpha2());

    const volScalarField& rho1 = mixture.thermo1().rho();
    const volScalarField& rho2 = mixture.thermo2().rho();

    const volScalarField& psi1 = mixture.thermo1().psi();
    const volScalarField& psi2 = mixture.thermo2().psi();

    volScalarField& p = mixture.p();
    volScalarField& T = mixture.T();

    volVectorField& U = UFluid[i];
    surfaceScalarField& phi = phiFluid[i];
    surfaceScalarField& rhoPhi = rhoPhiFluid[i];
    volScalarField& rho = rhoFluid[i];
    volScalarField& rhoCp = rhoCpFluid[i];
    volScalarField& dgdt = dgdtFluid[i];

    surfaceScalarField& alphaPhi10 = alphaPhi10Fluid[i];
    surfaceScalarField& alphaPhiUn = alphaPhiUnFluid[i];
    tmp<surfaceScalarField>& talphaPhi1Corr0 = talphaPhi1Corr0Fluid[i];
    const bool alphaRestart = alphaRestartFluid[i];

    compressible::turbulenceModel& turbulence = turbulenceFluid[i];
    interfacialFourierPhaseChange& phaseChange = phaseChangeFluid[i];

    volScalarField& p_rgh = p_rghFluid[i];
    const volScalarField& gh = ghFluid[i];
    const surfaceScalarField& ghf = ghfFluid[i];

    IOMRFZoneList& MRF = MRFfluid[i];
    fv::options& fvOptions = fluidFvOptions[i];

    const dimensionedScalar& pMin = pMinFluid[i];

    const dimensionedScalar initialMass
    (
        "initialMass",
        dimMass,
        initialMassFluid[i]
    );
