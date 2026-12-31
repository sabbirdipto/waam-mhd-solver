{
    if (arcOn && arcI_ > SMALL && arcPOn_)
    {
        const scalar tNow = runTime.value();
        const scalar xc   = arc_x0_ + arcV_*tNow;
        const scalar mu0  = 4.0*M_PI*1.0e-7;
        const scalar kp   = mu0*arcI_*arcI_/(8.0*M_PI*arcSigP_*arcSigP_);
        const scalar den  = 2.0*arcSigP_*arcSigP_;

        const vectorField& Cc = mesh.C().primitiveField();
        scalarField& pa = pArc.primitiveFieldRef();

        forAll(pa, celli)
        {
            const scalar dz = Cc[celli].z() - arc_z0_;
            if (dz > arcPzMax_) { pa[celli] = 0.0; continue; }

            const scalar dx = Cc[celli].x() - xc;
            const scalar dy = Cc[celli].y() - arc_y0_;
            const scalar e  = (dx*dx + dy*dy)/den;

            pa[celli] = (e > 30.0) ? 0.0 : kp*Foam::exp(-e);
        }

        pArc.correctBoundaryConditions();
    }
}
