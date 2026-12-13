if (finalIter)
{
    // Sealed-tank bookkeeping.  The tank has no inlet or outlet, so the
    // total mass must be constant to machine-level drift; the interfacial
    // phase change only moves mass between the phases.
    const dimensionedScalar totalMass = fvc::domainIntegrate(rho);
    const dimensionedScalar liquidMass = fvc::domainIntegrate(alpha1*rho1);
    const dimensionedScalar vapourMass = fvc::domainIntegrate(alpha2*rho2);

    const scalar drift = totalMass.value() - initialMass.value();

    Info<< "Region " << mesh.name() << " inventory:"
        << " total = " << totalMass.value() << " kg"
        << ", liquid = " << liquidMass.value() << " kg"
        << ", vapour = " << vapourMass.value() << " kg" << nl
        << "    mass drift = " << drift << " kg  ("
        << drift/max(initialMass.value(), VSMALL)*100.0 << " %)"
        << ", rate = "
        << (
               runTime.value() > VSMALL
             ? drift*1000.0*60.0/runTime.value()
             : 0.0
           )
        << " g/min" << endl;

    Info<< "    max|U| = " << max(mag(U)).value() << " m/s"
        << ", max|U| in liquid = "
        << max(mag(U)*pos(alpha1 - 0.5)).value() << " m/s"
        << ", max|U| in vapour = "
        << max(mag(U)*pos(0.5 - alpha1)).value() << " m/s" << endl;

    Info<< "    p min/max = " << min(p).value() << ' ' << max(p).value()
        << " Pa, volume-averaged p = "
        << (fvc::domainIntegrate(p)/fvc::domainIntegrate(alpha1+alpha2)).value()
        << " Pa" << endl;
}
