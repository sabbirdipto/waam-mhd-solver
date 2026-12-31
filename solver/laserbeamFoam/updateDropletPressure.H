{
    if (dropOn && dropPressure_)
    {
        const scalar tNow = runTime.value();
        const scalar xc   = arc_x0_ + arcV_*tNow;
        const scalar r2   = dropR_*dropR_;

        const vectorField& Cc = mesh.C().primitiveField();
        const vectorField& gA = gradAlpha.primitiveField();
        const scalarField& Vc = mesh.V();
        scalarField& pd = pDrop.primitiveFieldRef();

        const scalar p0 = dropPmdot_*dropV_/(M_PI*r2);

        scalar raw = 0.0;
        forAll(pd, celli)
        {
            const scalar dx = Cc[celli].x() - xc;
            const scalar dy = Cc[celli].y() - arc_y0_;
            pd[celli] = (dx*dx + dy*dy <= r2) ? p0 : 0.0;
            raw += pd[celli]*(-gA[celli].z())*Vc[celli];
        }
        reduce(raw, sumOp<scalar>());

        const scalar target = dropPmdot_*arcSym_*dropV_;
        if (raw > SMALL)
        {
            const scalar scale = target/raw;
            forAll(pd, celli) { pd[celli] *= scale; }

            if (runTime.outputTime() || tNow < SMALL)
            {
                Info<< "Droplet pressure (Ou Eq. 9, momentum flux): nominal "
                    << p0 << " Pa over r_d " << dropR_*1e3 << " mm; raw force "
                    << raw << " N, renormalised x" << scale << " to "
                    << target << " N" << endl;
            }
        }
        else
        {
            pd = 0.0;
            Info<< "Droplet pressure: WARNING no metal surface in the disc at t="
                << tNow << " -- term is zero" << endl;
        }

        pDrop.correctBoundaryConditions();
    }
}
