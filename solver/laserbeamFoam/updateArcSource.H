{
    if (arcGoldak)
    {
        const scalar tNow = runTime.value();
        const scalar xc = arc_x0_ + arcV_*tNow;

        const vectorField& Cc = mesh.C().primitiveField();
        const scalarField& a1 = alpha1.primitiveField();
        scalarField& q = arcSource.primitiveFieldRef();

        const scalar kf = 6.0*Foam::sqrt(3.0)*arc_ff_*arcPower_
                        /(arc_af_*arc_b_*arc_c_*M_PI*Foam::sqrt(M_PI));
        const scalar kr = 6.0*Foam::sqrt(3.0)*arc_fr_*arcPower_
                        /(arc_ar_*arc_b_*arc_c_*M_PI*Foam::sqrt(M_PI));

        forAll(q, celli)
        {
            const scalar dz = Cc[celli].z() - arc_z0_;
            if (dz > 0.0) { q[celli] = 0.0; continue; }

            const scalar dx = Cc[celli].x() - xc;
            const scalar dy = Cc[celli].y() - arc_y0_;
            const scalar a  = (dx > 0.0) ? arc_af_ : arc_ar_;
            const scalar k  = (dx > 0.0) ? kf : kr;

            const scalar e = 3.0*( dx*dx/(a*a)
                                 + dy*dy/(arc_b_*arc_b_)
                                 + dz*dz/(arc_c_*arc_c_) );
            if (e > 30.0) { q[celli] = 0.0; continue; }

            q[celli] = Foam::max(Foam::min(a1[celli], 1.0), 0.0)
                     * k * Foam::exp(-e);
        }

        scalar raw = 0.0;
        forAll(q, celli) { raw += q[celli]*mesh.V()[celli]; }
        reduce(raw, sumOp<scalar>());

        const scalar target = arcPower_*arcSym_;
        if (raw > SMALL)
        {
            const scalar scale = target/raw;
            forAll(q, celli) { q[celli] *= scale; }

            if (runTime.outputTime() || tNow < SMALL)
            {
                Info<< "Arc: " << raw << " W in metal below the surface, "
                    << "renormalised x" << scale << " to " << target << " W"
                    << " (raw " << 100.0*raw/target << "% of target)" << endl;
            }
        }
        else
        {
            Info<< "Arc: WARNING no metal under the arc at t=" << tNow
                << " -- source is zero" << endl;
        }

        arcSource.correctBoundaryConditions();
    }
}

{
    if (arcOu)
    {
        const scalar tNow = runTime.value();
        const scalar xc   = arc_x0_ + arcV_*tNow;
        const scalar den  = 2.0*arc_rb_*arc_rb_;
        const scalar kJ   = arcPower_/(M_PI*den);

        const vectorField& Cc = mesh.C().primitiveField();
        const scalarField& a1 = alpha1.primitiveField();
        const vectorField& gA = gradAlpha.primitiveField();
        scalarField& q = arcSource.primitiveFieldRef();

        scalar intercepted = 0.0;
        scalar raw = 0.0;
        forAll(q, celli)
        {
            const scalar dx = Cc[celli].x() - xc;
            const scalar dy = Cc[celli].y() - arc_y0_;
            const scalar e  = (dx*dx + dy*dy)/den;
            if (e > 30.0) { q[celli] = 0.0; continue; }

            const scalar qCSF = kJ*Foam::exp(-e)*Foam::max(-gA[celli].z(), 0.0);
            q[celli] = Foam::max(Foam::min(a1[celli], 1.0), 0.0)*qCSF;

            intercepted += qCSF*mesh.V()[celli];
            raw         += q[celli]*mesh.V()[celli];
        }
        reduce(intercepted, sumOp<scalar>());
        reduce(raw, sumOp<scalar>());

        const scalar target = arcPower_*arcSym_;
        if (raw > SMALL)
        {
            const scalar scale = target/raw;
            forAll(q, celli) { q[celli] *= scale; }

            if (runTime.outputTime() || tNow < SMALL)
            {
                Info<< "Arc (Ou, rb " << arc_rb_*1e3 << " mm uncalibrated): "
                    << "intercepted " << intercepted << " W ("
                    << 100.0*intercepted/target << "% of target), metal side "
                    << raw << " W (" << 100.0*raw/target << "%), "
                    << "renormalised x" << scale << " to " << target << " W"
                    << endl;
            }
        }
        else
        {
            Info<< "Arc: WARNING no metal surface under the arc at t=" << tNow
                << " -- source is zero" << endl;
        }

        arcSource.correctBoundaryConditions();
    }
}
