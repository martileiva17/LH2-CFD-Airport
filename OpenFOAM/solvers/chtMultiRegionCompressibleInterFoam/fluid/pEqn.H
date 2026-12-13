{
    volScalarField rAU("rAU", 1.0/UEqn.A());
    surfaceScalarField rAUf("rAUf", fvc::interpolate(rAU));
    volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U, p_rgh));

    surfaceScalarField phiHbyA
    (
        "phiHbyA",
        fvc::flux(HbyA)
      + MRF.zeroFilter(fvc::interpolate(rho*rAU)*fvc::ddtCorr(U, phi))
    );
    MRF.makeRelative(phiHbyA);

    surfaceScalarField phig
    (
        (
            mixture.surfaceTensionForce()
          - ghf*fvc::snGrad(rho)
        )*rAUf*mesh.magSf()
    );

    phiHbyA += phig;

    // Update the pressure BCs to ensure flux consistency
    constrainPressure(p_rgh, U, phiHbyA, rAUf, MRF);

    tmp<fvScalarMatrix> p_rghEqnComp1;
    tmp<fvScalarMatrix> p_rghEqnComp2;

    // Interfacial mass transfer, redistributed onto each phase's own side of
    // the interface.  INT(mDot1) + INT(mDot2) = 0 by construction, so the
    // sealed tank has no net mass source anywhere.
    const volScalarField& mDot1 = phaseChange.mDot1();
    const volScalarField& mDot2 = phaseChange.mDot2();

    {
        #include "rhofs.H"

        // Phase-1 (liquid).  The group
        //     (ddt(a1,rho1) + div(alphaPhi1*rho1f) - mDot1)/rho1
        //   - ddt(a1) - div(alphaPhi1)
        // is (a1/rho1)*Drho1/Dt, i.e. the LIQUID THERMAL DILATATION.  It is
        // retained unconditionally -- there is no "incompressible" flag that
        // can switch it off, which is the defect that lost 0.16 g/min in the
        // Euler-Euler solver.
        p_rghEqnComp1 =
            pos(alpha1)
           *(
                (
                    fvc::ddt(alpha1, rho1) + fvc::div(alphaPhi1*rho1f)
                  - (fvOptions(alpha1, mixture.thermo1().rho())&rho1)
                  - mDot1
                )/rho1
              - fvc::ddt(alpha1) - fvc::div(alphaPhi1)
              + (alpha1*psi1/rho1)*correction(fvm::ddt(p_rgh))
            );

        // Phase-2 (vapour)
        p_rghEqnComp2 =
            pos(alpha2)
           *(
                (
                    fvc::ddt(alpha2, rho2) + fvc::div(alphaPhi2*rho2f)
                  - (fvOptions(alpha2, mixture.thermo2().rho())&rho2)
                  - mDot2
                )/rho2
              - fvc::ddt(alpha2) - fvc::div(alphaPhi2)
              + (alpha2*psi2/rho2)*correction(fvm::ddt(p_rgh))
            );
    }

    // Cache p_rgh prior to solve for density update
    volScalarField p_rgh_0(p_rgh);

    for (int nonOrth=0; nonOrth<=nNonOrthCorr; ++nonOrth)
    {
        fvScalarMatrix p_rghEqnIncomp
        (
            fvc::div(phiHbyA)
          - fvm::laplacian(rAUf, p_rgh)
        );

        solve
        (
            p_rghEqnComp1() + p_rghEqnComp2() + p_rghEqnIncomp,
            p_rgh.select
            (
                finalIter && corr == nCorr-1 && nonOrth == nNonOrthCorr
            )
        );

        if (nonOrth == nNonOrthCorr)
        {
            p = max(p_rgh + (alpha1*rho1 + alpha2*rho2)*gh, pMin);
            p_rgh = p - (alpha1*rho1 + alpha2*rho2)*gh;

            phi = phiHbyA + p_rghEqnIncomp.flux();

            // ----------------------------------------------------------
            // Volumetric source for the phase-fraction equation.
            //
            // With E_i = (p_rghEqnComp_i & p_rgh) = (a_i/rho_i) Drho_i/Dt
            //                                     - S_i/rho_i,
            // the alpha1 source delivered to MULES is
            //     dgdt + a1*div(phi)
            // and, since the pressure equation sets div(phi) = -(E1 + E2) + r
            // with r the p_rgh residual field, this equals -E1 + a1*r.
            //
            // -E1 is the exact rate at which phase 1 must give up volume for
            // its MASS to be conserved.  a1*r is error, and in this sealed
            // tank it is not small: the dilatation being resolved,
            // (1/rho)Drho/Dt ~ 2e-5 1/s, sits five orders of magnitude below
            // the scale the pressure solve has to remove.  The liquid then
            // loses mass in proportion to the residual left in it -- measured
            // at 47 g/min full-tank with a relTol 0.001 p_rgh solve.
            //
            // The cure is therefore in system/<fluid>/fvSolution and NOT
            // here: p_rgh must be solved to a tight ABSOLUTE tolerance with
            // relTol 0 on EVERY corrector, so that r falls far below the
            // dilatation.  Rewriting dgdt to cancel a1*r analytically does
            // not work: alphaSuSp deliberately clips a source that would push
            // alpha out of [0,1], so the correction is discarded in exactly
            // the pure-liquid cells where it was needed (tested: no change).
            // ----------------------------------------------------------
            dgdt =
            (
                alpha1*(p_rghEqnComp2 & p_rgh)
              - alpha2*(p_rghEqnComp1 & p_rgh)
            );

            U = HbyA
              + rAU*fvc::reconstruct((phig + p_rghEqnIncomp.flux())/rAUf);
            U.correctBoundaryConditions();
            fvOptions.correct(U);
        }
    }

    // Update densities from the change in p_rgh
    mixture.thermo1().correctRho(psi1*(p_rgh - p_rgh_0));
    mixture.thermo2().correctRho(psi2*(p_rgh - p_rgh_0));

    rho = alpha1*rho1 + alpha2*rho2;

    // Correct p_rgh for consistency with p and the updated densities
    p_rgh = p - rho*gh;
    p_rgh.correctBoundaryConditions();

    if (finalIter && corr == nCorr-1)
    {
        #include "rhofs.H"

        const scalar R1 = fvc::domainIntegrate
        (
            fvc::ddt(alpha1, rho1) + fvc::div(alphaPhi1*rho1f) - mDot1
        ).value();

        const scalar R2 = fvc::domainIntegrate
        (
            fvc::ddt(alpha2, rho2) + fvc::div(alphaPhi2*rho2f) - mDot2
        ).value();

        const scalar dil1 =
            fvc::domainIntegrate(alpha1*fvc::ddt(rho1)/rho1).value();
        const scalar dil2 =
            fvc::domainIntegrate(alpha2*fvc::ddt(rho2)/rho2).value();

        Info<< "    phase mass residual: liquid = " << R1
            << " kg/s, vapour = " << R2 << " kg/s" << nl
            << "    dilatation INT(a/rho drho/dt): liquid = " << dil1
            << " m3/s, vapour = " << dil2 << " m3/s" << endl;
    }
}
