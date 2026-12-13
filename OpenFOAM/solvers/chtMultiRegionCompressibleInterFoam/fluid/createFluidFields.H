// Initialise fluid field pointer lists
PtrList<volVectorField> UFluid(fluidRegions.size());
PtrList<surfaceScalarField> phiFluid(fluidRegions.size());
PtrList<twoPhaseMixtureThermo> mixtureFluid(fluidRegions.size());
PtrList<volScalarField> rhoFluid(fluidRegions.size());
PtrList<volScalarField> rhoCpFluid(fluidRegions.size());
PtrList<surfaceScalarField> rhoPhiFluid(fluidRegions.size());
PtrList<volScalarField> dgdtFluid(fluidRegions.size());
PtrList<surfaceScalarField> alphaPhi10Fluid(fluidRegions.size());
PtrList<surfaceScalarField> alphaPhiUnFluid(fluidRegions.size());
List<bool> alphaRestartFluid(fluidRegions.size(), false);
List<tmp<surfaceScalarField>> talphaPhi1Corr0Fluid(fluidRegions.size());
PtrList<compressible::turbulenceModel> turbulenceFluid(fluidRegions.size());
PtrList<interfacialFourierPhaseChange> phaseChangeFluid(fluidRegions.size());
PtrList<volScalarField> p_rghFluid(fluidRegions.size());
PtrList<uniformDimensionedScalarField> hRefFluid(fluidRegions.size());
PtrList<volScalarField> ghFluid(fluidRegions.size());
PtrList<surfaceScalarField> ghfFluid(fluidRegions.size());
PtrList<IOMRFZoneList> MRFfluid(fluidRegions.size());
PtrList<fv::options> fluidFvOptions(fluidRegions.size());
PtrList<dimensionedScalar> pMinFluid(fluidRegions.size());

List<scalar> initialMassFluid(fluidRegions.size());

const uniformDimensionedVectorField& g = meshObjects::gravity::New(runTime);

// Populate fluid field pointer lists
forAll(fluidRegions, i)
{
    fvMesh& mesh = fluidRegions[i];

    Info<< "*** Reading fluid mesh thermophysical properties for region "
        << mesh.name() << nl << endl;

    Info<< "    Adding to p_rghFluid\n" << endl;
    p_rghFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "p_rgh",
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE
            ),
            mesh
        )
    );

    Info<< "    Adding to UFluid\n" << endl;
    UFluid.set
    (
        i,
        new volVectorField
        (
            IOobject
            (
                "U",
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE
            ),
            mesh
        )
    );

    Info<< "    Adding to phiFluid\n" << endl;
    phiFluid.set
    (
        i,
        new surfaceScalarField
        (
            IOobject
            (
                "phi",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            fvc::flux(UFluid[i])
        )
    );

    Info<< "    Constructing twoPhaseMixtureThermo\n" << endl;
    mixtureFluid.set(i, new twoPhaseMixtureThermo(UFluid[i], phiFluid[i]));

    Info<< "    Adding to rhoFluid\n" << endl;
    rhoFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "rho",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mixtureFluid[i].alpha1()*mixtureFluid[i].thermo1().rho()
          + mixtureFluid[i].alpha2()*mixtureFluid[i].thermo2().rho()
        )
    );

    // Mixture volumetric heat capacity.  It must be a PERSISTENT field: the
    // temperature equation needs fvc::ddt(rhoCp), and a locally reconstructed
    // field would have oldTime() equal to its own current value, silently
    // giving ddt = 0.
    Info<< "    Adding to rhoCpFluid\n" << endl;
    rhoCpFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "rhoCp",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mixtureFluid[i].alpha1()*mixtureFluid[i].thermo1().rho()
           *mixtureFluid[i].thermo1().Cp()
          + mixtureFluid[i].alpha2()*mixtureFluid[i].thermo2().rho()
           *mixtureFluid[i].thermo2().Cp()
        )
    );

    pMinFluid.set
    (
        i,
        new dimensionedScalar("pMin", dimPressure, mixtureFluid[i])
    );

    mesh.setFluxRequired(p_rghFluid[i].name());
    mesh.setFluxRequired(mixtureFluid[i].alpha1().name());

    Info<< "    Adding hRefFluid\n" << endl;
    hRefFluid.set
    (
        i,
        new uniformDimensionedScalarField
        (
            IOobject
            (
                "hRef",
                runTime.constant(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            ),
            dimensionedScalar(word::null, dimLength, Zero)
        )
    );

    dimensionedScalar ghRef
    (
        mag(g.value()) > SMALL
      ? g & (cmptMag(g.value())/mag(g.value()))*hRefFluid[i]
      : dimensionedScalar("ghRef", g.dimensions()*dimLength, 0)
    );

    ghFluid.set(i, new volScalarField("gh", (g & mesh.C()) - ghRef));
    ghfFluid.set(i, new surfaceScalarField("ghf", (g & mesh.Cf()) - ghRef));

    Info<< "    Adding to rhoPhiFluid\n" << endl;
    rhoPhiFluid.set
    (
        i,
        new surfaceScalarField
        (
            IOobject
            (
                "rhoPhi",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            fvc::interpolate(rhoFluid[i])*phiFluid[i]
        )
    );

    Info<< "    Adding to dgdtFluid\n" << endl;
    dgdtFluid.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "dgdt",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar(dimless/dimTime, Zero)
        )
    );

    // --- MULES alpha fluxes
    {
        IOobject alphaPhi10Header
        (
            IOobject::groupName("alphaPhi0", mixtureFluid[i].alpha1().group()),
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        );

        alphaRestartFluid[i] =
            alphaPhi10Header.typeHeaderOk<surfaceScalarField>(true);

        if (alphaRestartFluid[i])
        {
            Info<< "    Restarting alpha" << endl;
        }

        alphaPhi10Fluid.set
        (
            i,
            new surfaceScalarField
            (
                alphaPhi10Header,
                phiFluid[i]*fvc::interpolate(mixtureFluid[i].alpha1())
            )
        );

        alphaPhiUnFluid.set
        (
            i,
            new surfaceScalarField
            (
                IOobject
                (
                    "alphaPhiUn",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh,
                dimensionedScalar(phiFluid[i].dimensions(), Zero)
            )
        );
    }

    Info<< "    Adding to turbulenceFluid\n" << endl;
    turbulenceFluid.set
    (
        i,
        compressible::turbulenceModel::New
        (
            rhoFluid[i],
            UFluid[i],
            rhoPhiFluid[i],
            mixtureFluid[i]
        ).ptr()
    );
    turbulenceFluid[i].validate();

    Info<< "    Adding to phaseChangeFluid\n" << endl;
    phaseChangeFluid.set
    (
        i,
        new interfacialFourierPhaseChange(mixtureFluid[i])
    );

    Info<< "    Adding MRF\n" << endl;
    MRFfluid.set(i, new IOMRFZoneList(mesh));

    Info<< "    Adding fvOptions\n" << endl;
    fluidFvOptions.set(i, new fv::options(mesh));

    initialMassFluid[i] = fvc::domainIntegrate(rhoFluid[i]).value();

    Info<< "    Initial mass in region " << mesh.name() << " = "
        << initialMassFluid[i] << " kg" << endl;
}
