// Diagnostic switch for the quiescent-column isolation tests.
//     PIMPLE { solveAlpha no; }
// Freezing alpha removes VOF transport from the coupling so the pressure /
// density-jump behaviour can be tested on its own. The declarations below
// (alphaPhi1, alphaPhi2, contErr) are still needed by pEqn.H and TEqn.H, so
// only the SOLVE is skipped -- alphaPhi10 and rhoPhi are then built with the
// same conservative phase-flux form alphaEqn.H uses:
//     rhoPhi = alphaPhi10*(rho1f - rho2f) + phi*rho2f
// this solver carries the PIMPLE dict as `pimpleDict` (from
// readFluidMultiRegionPIMPLEControls.H), not a pimpleControl object.
const bool solveAlpha_ = pimpleDict.getOrDefault("solveAlpha", true);

tmp<surfaceScalarField> talphaPhi1(alphaPhi10);

if (nAlphaSubCycles > 1)
{
    const dimensionedScalar totalDeltaT = runTime.deltaT();

    talphaPhi1.reset
    (
        new surfaceScalarField
        (
            mesh.newIOobject("alphaPhi1"),
            mesh,
            dimensionedScalar(alphaPhi10.dimensions(), Zero)
        )
    );

    surfaceScalarField rhoPhiSum
    (
        mesh.newIOobject("rhoPhiSum"),
        mesh,
        dimensionedScalar(rhoPhi.dimensions(), Zero)
    );

    for
    (
        subCycle<volScalarField> alphaSubCycle(alpha1, nAlphaSubCycles);
        !(++alphaSubCycle).end();
    )
    {
        if (solveAlpha_)
        {
            #include "alphaEqn.H"
        }
        else
        {
            #include "rhofs.H"
            alphaPhi10 = fvc::interpolate(alpha1)*phi;
            rhoPhi = alphaPhi10*(rho1f - rho2f) + phi*rho2f;
        }
        talphaPhi1.ref() += (runTime.deltaT()/totalDeltaT)*alphaPhi10;
        rhoPhiSum += (runTime.deltaT()/totalDeltaT)*rhoPhi;
    }

    rhoPhi = rhoPhiSum;
}
else if (solveAlpha_)
{
    #include "alphaEqn.H"
}
else
{
    #include "rhofs.H"
    alphaPhi10 = fvc::interpolate(alpha1)*phi;
    rhoPhi = alphaPhi10*(rho1f - rho2f) + phi*rho2f;
}

rho == alpha1*rho1 + alpha2*rho2;

const surfaceScalarField& alphaPhi1 = talphaPhi1();
surfaceScalarField alphaPhi2("alphaPhi2", phi - alphaPhi1);

// Mixture continuity error.  The interfacial phase change is a pure transfer
// between the phases, so it contributes nothing here: in the sealed tank the
// TOTAL mass has no source at all.
volScalarField::Internal contErr
(
    (
        fvc::ddt(rho) + fvc::div(rhoPhi)
      - (fvOptions(alpha1, mixture.thermo1().rho())&rho1)
      - (fvOptions(alpha2, mixture.thermo2().rho())&rho2)
    )()
);
