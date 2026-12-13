// Timestep constraints over all fluid regions.
//
// NOTE: VOF has ONE velocity field, so the Courant number below is that of
// the mass-carrying flux.  There is no per-phase flux and therefore no way
// for a phase velocity in cells containing none of that phase to set the
// timestep -- which is what made the Euler-Euler interface refinement ~10x
// more expensive than it should have been.

scalar CoNum = -GREAT;
scalar alphaCoNum = 0.0;
scalar capCoNum = 0.0;

{
    const scalar maxAlphaCo
    (
        runTime.controlDict().getOrDefault<scalar>("maxAlphaCo", maxCo)
    );

    forAll(fluidRegions, regioni)
    {
        const fvMesh& mesh = fluidRegions[regioni];

        if (!mesh.nInternalFaces())
        {
            continue;
        }

        const surfaceScalarField& phi = phiFluid[regioni];

        const scalarField sumPhi
        (
            fvc::surfaceSum(mag(phi))().primitiveField()
        );

        const scalar regionCoNum =
            0.5*gMax(sumPhi/mesh.V().field())*runTime.deltaTValue();

        // Interface Courant number
        const scalarField sumPhiInt
        (
            mixtureFluid[regioni].nearInterface()().primitiveField()*sumPhi
        );

        const scalar regionAlphaCoNum =
            0.5*gMax(sumPhiInt/mesh.V().field())*runTime.deltaTValue();

        Info<< "Region: " << mesh.name()
            << " Courant Number max: " << regionCoNum
            << " Interface Courant Number max: " << regionAlphaCoNum
            << endl;

        CoNum = Foam::max(CoNum, regionCoNum);
        alphaCoNum = Foam::max(alphaCoNum, regionAlphaCoNum);

        // -----------------------------------------------------------------
        // Capillary (Brackbill) constraint
        //
        //   dt_sigma = sqrt( (rho1 + rho2) dx^3 / (4 pi sigma) )
        //
        // The explicit surface-tension force is a spring on the interface;
        // step past its period and the interface cells fill with parasitic
        // currents.  Not academic here: on the 0.15 mm interface band with
        // sigma = 0.009 N/m the limit is 1.6e-4 s, and letting the adjustable
        // timestep walk past it produced 5 m/s of spurious vapour velocity in
        // a tank whose real velocities are millimetres per second -- which
        // would have wrecked the interfacial conduction that sets the
        // evaporation rate.  Enforced here rather than left to maxDeltaT.
        //
        // Only the "constant" surfaceTensionModel exposes a plain number in
        // the dictionary; for any other model this is skipped and maxDeltaT
        // must be set by hand.
        // -----------------------------------------------------------------
        scalar sigmaVal = 0;
        {
            const dictionary* sdPtr = mixtureFluid[regioni].findDict("sigma");

            if (sdPtr)
            {
                sdPtr->readIfPresent("sigma", sigmaVal);
            }
        }

        if (sigmaVal > SMALL)
        {
            const tmp<volScalarField> trho1 =
                mixtureFluid[regioni].thermo1().rho();
            const tmp<volScalarField> trho2 =
                mixtureFluid[regioni].thermo2().rho();

            const scalar rhoSum =
                gMax(trho1().primitiveField())
              + gMax(trho2().primitiveField());

            const scalar dxMin =
                1.0
               /gMax
                (
                    mesh.surfaceInterpolation::deltaCoeffs().primitiveField()
                );

            const scalar deltaTcap =
                Foam::sqrt
                (
                    rhoSum*dxMin*dxMin*dxMin
                   /(4.0*constant::mathematical::pi*sigmaVal)
                );

            capCoNum = Foam::max(capCoNum, runTime.deltaTValue()/deltaTcap);

            Info<< "Region: " << mesh.name()
                << " capillary deltaT limit: " << deltaTcap
                << " s (current/limit = "
                << runTime.deltaTValue()/deltaTcap << ')' << endl;
        }
    }

    // Fold the interface Courant limit into CoNum so that the shared
    // setMultiRegionDeltaT honours maxAlphaCo as well as maxCo ...
    if (maxAlphaCo > SMALL)
    {
        CoNum = Foam::max(CoNum, alphaCoNum*maxCo/maxAlphaCo);
    }

    // ... and the capillary limit, as an equivalent Courant number
    CoNum = Foam::max(CoNum, capCoNum*maxCo);
}

Info<< "Courant Number max: " << CoNum << endl;
