{

    if (dropOn && !dropTA_ && !dropNone_)
    {
        dropletForce.primitiveFieldRef() = vector::zero;

        const scalar tNow = runTime.value();
        const scalar dt   = runTime.deltaTValue();

        const scalar xc = arc_x0_ + arcV_*tNow;
        const scalar yc = arc_y0_;

        const vectorField& Cc = mesh.C().primitiveField();
        const scalarField& Vc = mesh.V();
        scalarField& a1 = alpha1.primitiveFieldRef();
        scalarField& Tf = T.primitiveFieldRef();
        scalarField& e1 = epsilon1.primitiveFieldRef();

        scalarField& a1o = alpha1.oldTime().primitiveFieldRef();
        scalarField& Tfo = T.oldTime().primitiveFieldRef();
        scalarField& e1o = epsilon1.oldTime().primitiveFieldRef();

        scalarField& rhoo   = rho.oldTime().primitiveFieldRef();
        scalarField& rhoCpo = rhoCp.oldTime().primitiveFieldRef();
        const scalar rhoDrop   = rho1.value();

        const scalar rhoCpDrop = rhoDrop*cpMetal(dropTinj_);

        const scalar hDrop =
            cpMetalIntegral(TRef.value(), dropTinj_) + LatentHeat1.value();

        dropOwed_ += dropVdot_*dt;

        if (dropOwed_ >= dropVdrop_)
        {

            scalar zTop = -GREAT;
            forAll(Cc, celli)
            {
                const scalar dx = Cc[celli].x() - xc;
                const scalar dy = Cc[celli].y() - yc;
                if (dx*dx + dy*dy <= dropR_*dropR_ && a1[celli] > 0.5)
                {
                    zTop = Foam::max(zTop, Cc[celli].z());
                }
            }
            reduce(zTop, maxOp<scalar>());
            if (zTop < -GREAT/2) { zTop = arc_z0_; }

            dropZc_ = zTop + dropGap_ + dropR_;
            dropXc_ = xc;
            dropYc_ = yc;

            scalar placed = 0.0, hNew = 0.0, hClip = 0.0;
            label  nCell  = 0;
            forAll(Cc, celli)
            {
                const scalar dx = Cc[celli].x() - dropXc_;
                const scalar dy = Cc[celli].y() - dropYc_;
                const scalar dz = Cc[celli].z() - dropZc_;
                if (dx*dx + dy*dy + dz*dz <= dropR_*dropR_)
                {

                    placed += (1.0 - a1[celli])*Vc[celli];

                    hNew += (1.0 - a1[celli])*Vc[celli]*rhoDrop*hDrop;
                    hClip += a1[celli]*Vc[celli]*rhoDrop
                           *(
                                cpMetalIntegral(Tf[celli], dropTinj_)
                              + LatentHeat1.value()*(1.0 - e1[celli])
                            );
                    a1[celli]  = 1.0;   a1o[celli]  = 1.0;
                    Tf[celli]  = dropTinj_; Tfo[celli] = dropTinj_;
                    e1[celli]  = 1.0;   e1o[celli]  = 1.0;
                    rhoo[celli]   = rhoDrop;
                    rhoCpo[celli] = rhoCpDrop;
                    if (twoMetal && plateVol[celli] > 0)
                    {
                        const scalar Y = min(plateVol[celli], scalar(1));
                        rhoo[celli] = Y*rhoP.value() + (1.0 - Y)*rhoDrop;
                        rhoCpo[celli] = Y*rhoP.value()*cpPL + (1.0 - Y)*rhoCpDrop;
                    }

                    nCell++;
                }
            }
            reduce(placed, sumOp<scalar>());
            reduce(nCell,  sumOp<label>());
            reduce(hNew,   sumOp<scalar>());
            reduce(hClip,  sumOp<scalar>());
            dropHinj_  += hNew;
            dropHclip_ += hClip;

            dropOwed_ -= placed;
            dropImpactEnd_ = tNow + dropTau_;
            dropNum_++;

            alpha1.correctBoundaryConditions();
            T.correctBoundaryConditions();
            epsilon1.correctBoundaryConditions();

            Info<< "Droplet " << dropNum_ << " at t=" << tNow
                << "  centre (" << dropXc_*1e3 << " " << dropYc_*1e3
                << " " << dropZc_*1e3 << ") mm"
                << "  " << nCell << " cells"
                << "  placed " << placed*1e9 << " mm^3"
                << " of " << dropVdrop_*1e9 << " nominal"
                << "  (carried " << dropOwed_*1e9 << " mm^3)" << endl;
            {

                const scalar span = tNow - dropT0_;
                Info<< "Droplet energy: " << hNew << " J new metal, "
                    << hClip << " J reheating overlapped metal";
                if (span > SMALL)
                {
                    Info<< "  | run mean " << dropHinj_/arcSym_/span
                        << " W new (+" << dropHclip_/arcSym_/span
                        << " W overlap)";
                    if (arcHd_ > SMALL)
                    {
                        Info<< " vs Hd " << arcHd_ << " W subtracted from"
                            << " the arc";
                    }
                }
                Info<< endl;
            }

            if (nCell == 0)
            {
                const scalar zDomTop = mesh.bounds().max().z();
                Info<< "Droplet: spawn BLOCKED, retrying next step (not a"
                    << " resolution problem; owed volume carries over)."
                    << " Highest metal within " << 1000.0*dropR_
                    << " mm of the torch axis is at z = " << 1000.0*zTop
                    << " mm, so the centre z = " << 1000.0*dropZc_ << " mm ";
                if (dropZc_ - dropR_ >= zDomTop)
                {
                    Info<< "puts the sphere wholly above the domain top (z = "
                        << 1000.0*zDomTop << " mm): detached metal under the"
                        << " torch, typically spatter at the ceiling.";
                }
                else
                {
                    Info<< "leaves no cell centre inside the sphere.";
                }
                Info<< endl;
            }
            else if (nCell < 4)
            {
                Info<< "Droplet: WARNING only " << nCell << " cells in the"
                    << " sphere -- the mesh cannot resolve a "
                    << 2000.0*dropR_ << " mm droplet. Refine, or switch to"
                    << " the smooth-source form." << endl;
            }
        }

        if (!dropPressure_ && tNow < dropImpactEnd_ && dropTau_ > SMALL)
        {
            const scalar tSince = tNow - (dropImpactEnd_ - dropTau_);
            const scalar zc = dropZc_ - dropV_*tSince;

            scalar wsum = 0.0;
            scalarField w(Cc.size(), 0.0);
            forAll(Cc, celli)
            {
                const scalar dx = Cc[celli].x() - dropXc_;
                const scalar dy = Cc[celli].y() - dropYc_;
                const scalar dz = Cc[celli].z() - zc;
                if (dx*dx + dy*dy + dz*dz <= dropR_*dropR_)
                {
                    w[celli] = Foam::max(Foam::min(a1[celli], 1.0), 0.0)
                             * Vc[celli];
                    wsum += w[celli];
                }
            }
            reduce(wsum, sumOp<scalar>());

            if (wsum > SMALL)
            {

                const scalar Ftot = dropMass_*dropV_/dropTau_;
                vectorField& fI = dropletForce.primitiveFieldRef();
                forAll(fI, celli)
                {
                    if (w[celli] > 0.0)
                    {
                        fI[celli] =
                            vector(0, 0, -1)*Ftot*w[celli]/(wsum*Vc[celli]);
                    }
                }
            }
        }

        dropletForce.correctBoundaryConditions();
    }
}
