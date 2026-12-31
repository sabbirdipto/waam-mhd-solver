if (twoMetal)
{
    if (pimple.nCorrPIMPLE() > 1 || mthd.valid() || dropTA_ || !twoBranchCp || !twoBranchKappa)
    {
        FatalErrorInFunction << "plate {}: needs nOuterCorrectors 1, electromagnetics false, "
            << "discrete droplets and two-branch cp and kappa for the wire metal" << exit(FatalError);
    }
    metalPhiP = (rhoPhi - rho2*phi)/(rho1 - rho2);

    volScalarField Yo(plateY);
    forAll(Yo, c)
    {
        const scalar ao = alpha1.oldTime()[c];
        Yo[c] = (ao > 1e-6) ? max(min(plateVol[c]/ao, scalar(1)), scalar(0)) : scalar(0);
    }
    Yo.correctBoundaryConditions();
    const surfaceScalarField platePhi(metalPhiP*upwind<scalar>(mesh, metalPhiP).interpolate(Yo));

    plateVol.primitiveFieldRef() -=
        runTime.deltaTValue()*fvc::surfaceIntegrate(platePhi)().primitiveField();
    scalar clip = 0;
    forAll(plateVol, c)
    {
        const scalar v = max(min(plateVol[c], max(alpha1[c], scalar(0))), scalar(0));
        clip += (v - plateVol[c])*mesh.V()[c];
        plateVol[c] = v;
    }
    static scalar clipSum = 0;
    clipSum += returnReduce(clip, sumOp<scalar>());
    plateVol.correctBoundaryConditions();
    updatePlateProps();

    rho += plateVol*(rhoP - rho1);
    rhoPhi += (rhoP - rho1)*platePhi;

    static bool plateFirst = true;
    if (plateFirst || runTime.writeTime())
    {
        plateFirst = false;
        scalar above = 0;
        forAll(plateVol, c) { if (mesh.C()[c].z() > plateTopZ) { above += plateVol[c]*mesh.V()[c]; } }
        reduce(above, sumOp<scalar>());
        Info<< "TWO METALS t " << runTime.value() << ": plate metal "
            << gSum(plateVol.primitiveField()*mesh.V().field())*1e9 << " mm3 (" << above*1e9
            << " above the plate top), clipped so far " << clipSum*1e9 << " mm3" << endl;
    }
}
