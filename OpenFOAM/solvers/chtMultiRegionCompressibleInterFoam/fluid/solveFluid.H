if (finalIter)
{
    mesh.data().setFinalIteration(true);
}

{
    #include "alphaControls.H"
    #include "compressibleAlphaEqnSubCycle.H"

    #include "UEqn.H"

    #include "TEqn.H"

    // --- Pressure corrector loop
    for (int corr=0; corr<nCorr; ++corr)
    {
        #include "pEqn.H"
    }

    if (!turbOnFinalIterOnly || finalIter)
    {
        turbulence.correct();
    }
}

#include "fluidRegionInfo.H"

if (finalIter)
{
    mesh.data().setFinalIteration(false);
}
