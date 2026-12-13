{
    // --------------------------------------------------------------------
    // Mixture temperature equation, bounded (non-conservative) form:
    //
    //   rhoCp DT/Dt = div(kappaEff grad T)
    //               + (a1 dpdt1 + a2 dpdt2) Dp/Dt      pressure work
    //               - h_fg mDot                        latent heat
    //
    // discretised as
    //
    //   ddt(rhoCp,T) + div(rhoCpPhi,T)
    //     - Sp( ddt(rhoCp) + div(rhoCpPhi), T ) - lap(kappaEff,T) = ...
    //
    // The Sp term is not optional.  rhoCp jumps by a factor of ~340 across
    // the interface (1.64e6 J/m3/K in LN2 against 4.9e3 in the vapour), and
    // the purely conservative form ddt(rhoCp T) then multiplies T by
    // rhoCp^n-1/rhoCp^n in any cell whose phase content changes: with this
    // density ratio that is an unbounded amplifier, and it diverged in a few
    // hundred timesteps (T reached 93 K in a tank whose hottest wall is 86 K).
    //
    // Energy is still conserved exactly in the integral: summing the equation
    // over the closed region, the Sp term contributes INT(T*(Cp2-Cp1)*mDot)
    // and, added to the latent sink -INT(h_fg*mDot), reproduces
    //     d/dt INT(rho h) = Q_wall + INT(pressure work),
    // which is the closure test.
    //
    // Note the diffusion coefficient is the mixture kappaEff -- the SAME
    // quantity the conjugate turbulentTemperatureRadCoupledMixed boundary
    // condition returns for kappaMethod fluidThermo, so the wall coupling is
    // consistent with the operator it feeds.
    // --------------------------------------------------------------------

    const volScalarField Cp1(mixture.thermo1().Cp());
    const volScalarField Cp2(mixture.thermo2().Cp());

    // Persistent field: assignment stores the old time level first, which is
    // what makes fvc::ddt(rhoCp) below meaningful.
    rhoCp = alpha1*rho1*Cp1 + alpha2*rho2*Cp2;

    #include "rhofs.H"

    surfaceScalarField rhoCpPhi
    (
        "rhoCpPhi",
        alphaPhi1*rho1f*fvc::interpolate(Cp1)
      + alphaPhi2*rho2f*fvc::interpolate(Cp2)
    );

    const volScalarField kappaEff("kappaEff", turbulence.kappaEff());

    phaseChange.correct(kappaEff);

    // Material derivative of pressure, applied only to the phases whose
    // thermodynamics can absorb it (the dpdt switch in each phase's
    // thermophysicalProperties).  For the sealed tank this is the V dp/dt
    // term of the ullage; the icoPolynomial liquid has "dpdt no" and
    // therefore receives none, which is consistent with h = h(T) at psi = 0.
    volScalarField pWork
    (
        "pWork",
        (
            alpha1*dimensionedScalar(dimless, mixture.thermo1().dpdt() ? 1 : 0)
          + alpha2*dimensionedScalar(dimless, mixture.thermo2().dpdt() ? 1 : 0)
        )
       *(
            fvc::ddt(p)
          + fvc::div(phi, p)
          - p*fvc::div(phi)
        )
    );

    fvScalarMatrix TEqn
    (
        fvm::ddt(rhoCp, T)
      + fvm::div(rhoCpPhi, T)
      - fvm::Sp(fvc::ddt(rhoCp) + fvc::div(rhoCpPhi), T)
      - fvm::laplacian(kappaEff, T)
     ==
        pWork
      + phaseChange.TSource(T)
      + fvOptions(rhoCp, T)
    );

    TEqn.relax();

    fvOptions.constrain(TEqn);

    TEqn.solve(T.select(finalIter));

    fvOptions.correct(T);

    // The interfacial mass transfer is whatever the energy sink just
    // removed, so mass and energy transfer are the same number.
    phaseChange.updateMDot(T);

    mixture.correctThermo();
    mixture.correct();

    Info<< "Min/max T:" << min(T).value() << ' ' << max(T).value() << endl;

    phaseChange.info();

    if (finalIter)
    {
        Info<< "    pressure work = "
            << fvc::domainIntegrate(pWork).value() << " W"
            << ", interfacial heat = "
            << fvc::domainIntegrate
               (
                   phaseChange.hfg()*phaseChange.mDot()
               ).value()
            << " W" << nl
            << "    enthalpy INT(rho h) = "
            << fvc::domainIntegrate
               (
                   alpha1*rho1*mixture.thermo1().he(p, T)
                 + alpha2*rho2*mixture.thermo2().he(p, T)
               ).value()
            << " J" << endl;
    }
}
