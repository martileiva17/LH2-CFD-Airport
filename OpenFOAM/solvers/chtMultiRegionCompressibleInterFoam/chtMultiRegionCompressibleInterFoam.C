/*---------------------------------------------------------------------------*\
Application
    chtMultiRegionCompressibleInterFoam

Group
    grpHeatTransferSolvers grpMultiphaseSolvers

Description
    Transient solver for conjugate heat transfer between solid regions and a
    fluid region containing two compressible, non-isothermal, immiscible
    fluids resolved with a VOF (volume-of-fluid) interface-capturing
    approach, with conduction-limited interfacial phase change.

    Fluid region  : compressibleInterFoam (one mixture momentum equation,
                    one mixture temperature, MULES-limited alpha transport)
                    plus an interfacial Fourier phase-change closure.
    Solid regions : chtMultiRegionFoam solid enthalpy conduction.
    Coupling      : the standard
                    compressible::turbulentTemperatureRadCoupledMixed
                    boundary condition on T; on the fluid side
                    "kappaMethod fluidThermo" returns the mixture kappaEff,
                    which is exactly the coefficient of the laplacian in the
                    fluid temperature equation.

    Written for sealed cryogenic tank self-pressurisation (Seo & Jeong LN2).

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "CMULES.H"
#include "EulerDdtScheme.H"
#include "CrankNicolsonDdtScheme.H"
#include "subCycle.H"
#include "twoPhaseMixtureThermo.H"
#include "turbulentFluidThermoModel.H"
#include "interfacialFourierPhaseChange.H"
#include "regionProperties.H"
#include "solidRegionDiffNo.H"
#include "solidThermo.H"
#include "radiationModel.H"
#include "fixedGradientFvPatchFields.H"
#include "fvOptions.H"
#include "coordinateSystem.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Transient solver for conjugate heat transfer between solid regions"
        " and a VOF two-phase compressible fluid region with"
        " conduction-limited interfacial phase change."
    );

    #define NO_CONTROL
    #define CREATE_MESH createMeshesPostProcess.H
    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMeshes.H"
    #include "createFields.H"
    #include "createTimeControls.H"
    #include "readSolidTimeControls.H"
    #include "compressibleMultiRegionCourantNo.H"
    #include "solidRegionDiffusionNo.H"
    #include "setInitialMultiRegionDeltaT.H"

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readTimeControls.H"
        #include "readSolidTimeControls.H"
        #include "readPIMPLEControls.H"

        #include "compressibleMultiRegionCourantNo.H"
        #include "solidRegionDiffusionNo.H"
        #include "setMultiRegionDeltaT.H"

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        if (nOuterCorr != 1)
        {
            forAll(fluidRegions, i)
            {
                #include "storeOldFluidFields.H"
            }
        }

        // --- Outer (region-coupling) corrector loop
        for (int oCorr=0; oCorr<nOuterCorr; ++oCorr)
        {
            const bool finalIter = (oCorr == nOuterCorr-1);

            forAll(fluidRegions, i)
            {
                fvMesh& mesh = fluidRegions[i];

                Info<< "\nSolving for fluid region " << mesh.name() << endl;

                #include "readFluidMultiRegionPIMPLEControls.H"
                #include "setRegionFluidFields.H"
                #include "solveFluid.H"
            }

            forAll(solidRegions, i)
            {
                fvMesh& mesh = solidRegions[i];

                Info<< "\nSolving for solid region " << mesh.name() << endl;

                #include "readSolidMultiRegionPIMPLEControls.H"
                #include "setRegionSolidFields.H"
                #include "solveSolid.H"
            }
        }

        runTime.write();

        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
