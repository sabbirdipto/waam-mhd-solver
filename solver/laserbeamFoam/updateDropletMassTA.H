{
    if (dropOn && dropTA_)
    {
        const scalar tNow = runTime.value();
        const scalar dt   = runTime.deltaTValue();
        const scalar xc = arc_x0_ + arcV_*tNow;
        const scalar yc = arc_y0_;
        const scalar R2 = dropMassR_*dropMassR_;

        scalarField& snk = dropletMassSink.primitiveFieldRef();
        snk = 0.0;

        dropOwed_ += dropVdot_*dt;

        const scalarField& Tf = T.primitiveField();
        scalarField& a1  = alpha1.primitiveFieldRef();

        DynamicList<label> kk;
        DynamicList<scalar> ww;
        scalar W = 0.0;
        forAll(cavCols_, k)
        {
            const scalar hx = 0.5*cavColDx_[k], hy = 0.5*cavColDy_[k];
            if
            (
                mag(cavColX_[k] - xc) > dropMassR_ + hx
             || mag(cavColY_[k] - yc) > dropMassR_ + hy
            )
            {
                continue;
            }
            label inside = 0;
            for (label i = 0; i < 8; i++)
            {
                const scalar px = cavColX_[k] - hx + (i + 0.5)*hx/4.0 - xc;
                for (label j = 0; j < 8; j++)
                {
                    const scalar py = cavColY_[k] - hy + (j + 0.5)*hy/4.0 - yc;
                    if (px*px + py*py <= R2) { inside++; }
                }
            }
            if (inside == 0) { continue; }

            const labelList& col = cavCols_[k];
            label ks = col.size();
            forAll(col, j)
            {
                if (a1[col[j]] < 0.5) { ks = j; break; }
            }
            const label cr = col[max(ks - 1, label(0))];
            if (Tf[cr] < TliquidusMetal) { continue; }
            const scalar w = (inside/64.0)*cavColDx_[k]*cavColDy_[k];
            kk.append(k);
            ww.append(w);
            W += w;
        }
        reduce(W, sumOp<scalar>());

        scalar placed = 0.0, hm = 0.0, hc = 0.0, hg = 0.0, crS = 0.0, crL = 0.0;
        label nCol = 0, nCell = 0;

        const scalar toPlace = min(dropOwed_, 2.0*dropVdot_*dt);

        scalarField& a1o = alpha1.oldTime().primitiveFieldRef();
        scalarField& rhoo   = rho.oldTime().primitiveFieldRef();
        scalarField& rhoCpo = rhoCp.oldTime().primitiveFieldRef();
        const scalarField& e1 = epsilon1.primitiveField();
        const scalarField& Vc = mesh.V();
        const scalar r1 = rho1.value(), r2 = rho2.value();
        const scalar TR = TRef.value(), L1 = LatentHeat1.value();

        if (W > 0.0 && toPlace > 0.0)
        {
            forAll(kk, i)
            {
                const labelList& col = cavCols_[kk[i]];
                scalar want = toPlace*ww[i]/W;
                label ks = col.size();
                forAll(col, j)
                {
                    if (a1[col[j]] < 0.5) { ks = j; break; }
                }
                bool used = false;
                for (label j = max(ks - 1, label(0)); j < col.size(); j++)
                {
                    if (want <= 0.0) { break; }
                    const label c = col[j];

                    if (Tf[c] < TliquidusMetal) { break; }
                    const scalar cap = max(1.0 - a1[c], 0.0)*Vc[c];
                    if (cap <= 0.0) { continue; }
                    const scalar dV = min(cap, want);
                    want -= dV;
                    const scalar an = min(a1[c] + dV/Vc[c], 1.0);

                    const scalar h =
                        cpMetalIntegral(TR, Tf[c]) + L1*e1[c];
                    const scalar Em = r1*dV*h;
                    const scalar Ec = Em - r1*dV*dropHliq_;
                    snk[c] -= Ec/(Vc[c]*dt);
                    hm += Em;
                    hc += Ec;
                    hg += r2*dV*polycp_g.integral(TR, Tf[c]);
                    if (Tf[c] < TsolidusMetal)  { crS += dV; }
                    if (Tf[c] < TliquidusMetal) { crL += dV; }

                    a1[c]  = an;
                    a1o[c] = an;
                    rhoo[c] = an*r1 + (1.0 - an)*r2;
                    rhoCpo[c] = rhoo[c]
                       *(an*cpMetal(Tf[c]) + (1.0 - an)*polycp_g.value(Tf[c]));
                    placed += dV;
                    nCell++;
                    used = true;
                }
                if (used) { nCol++; }
            }
        }
        reduce(placed, sumOp<scalar>());
        reduce(hm, sumOp<scalar>());
        reduce(hc, sumOp<scalar>());
        reduce(hg, sumOp<scalar>());
        reduce(crS, sumOp<scalar>());
        reduce(crL, sumOp<scalar>());
        reduce(nCol, sumOp<label>());
        reduce(nCell, sumOp<label>());

        const scalar due = dropVdot_*dt;
        dropTAnStep_ += 1.0;
        if (placed <= 0.0) { dropTAnNone_ += 1.0; }
        else if (placed < (1.0 - 1e-9)*min(toPlace, dropOwed_))
        {
            dropTAnPart_ += 1.0;
        }
        dropTAlate_ += max(placed - due, 0.0);
        dropOwed_ -= placed;
        dropTAowedMax_ = max(dropTAowedMax_, dropOwed_);
        dropTAvol_  += placed;
        dropTAh_    += hm;
        dropTAsink_ += hc;
        dropTAgas_  += hg;
        dropTAcrS_  += crS;
        dropTAcrL_  += crL;

        alpha1.correctBoundaryConditions();
        dropletMassSink.correctBoundaryConditions();

        static bool taFirst = true;
        static scalar taVol0 = dropTAvol_ - placed, taOwed0 = dropOwed_ + placed - dropVdot_*dt;
        if (runTime.outputTime() || taFirst)
        {

            scalar fsum = 0.0;
            forAll(snk, c) { fsum += snk[c]*Vc[c]*dt; }
            reduce(fsum, sumOp<scalar>());
            const scalar span = tNow - dropT0_;
            Info<< "Droplet mass TA: t=" << tNow << " placed " << placed*1e9
                << " mm^3 this step in " << nCell << " cells / " << nCol
                << " columns (disc r " << dropMassR_*1e3 << " mm, axis x "
                << xc*1e3 << " mm), owed " << dropOwed_*1e9 << " mm^3;"
                << " molten footprint " << W*1e6 << " mm^2 of the disc's "
                << M_PI*R2*1e6 << nl
                << "        step correction " << hc << " J (carried at T_cell "
                << hm << " J, at T_liq " << hm - hc << " J), sink field "
                << -fsum << " J (diff " << hc + fsum << " J)" << nl
                << "        carry-over: steps " << dropTAnStep_ << ", placed"
                << " none " << dropTAnNone_ << ", placed part "
                << dropTAnPart_ << ", volume placed late "
                << dropTAlate_*1e9 << " mm^3 ("
                << (dropTAvol_ > 0.0 ? 100.0*dropTAlate_/dropTAvol_ : 0.0)
                << " % of placed), max owed " << dropTAowedMax_*1e9
                << " mm^3" << nl
                << "        cumulative placed " << dropTAvol_*1e9
                << " mm^3; this run: placed + owed change "
                << (dropTAvol_ - taVol0 + dropOwed_ - taOwed0)*1e9
                << " mm^3 vs Vdot*(t - t0) " << dropVdot_*span*1e9
                << " mm^3 (t0 " << dropT0_ << ");"
                << " placed alone " << (dropTAvol_ - taVol0)*1e9
                << " mm^3; crust: below solidus "
                << (dropTAvol_ > 0.0 ? 100.0*dropTAcrS_/dropTAvol_ : 0.0)
                << " %, below liquidus "
                << (dropTAvol_ > 0.0 ? 100.0*dropTAcrL_/dropTAvol_ : 0.0)
                << " %" << endl;

            Info<< "Droplet mass TA energy: carried " << dropTAh_ << " J sink "
                << dropTAsink_ << " J gas " << dropTAgas_ << " J" << endl;

            if (span > 0.0)
            {

                const scalar Pm =
                    r1*(dropTAvol_ - taVol0)*dropHliq_/(span*arcSym_);
                Info<< "Droplet mass TA: mass at T_liq "
                    << Pm << " W (this run, placed) + cylinder " << cavP_
                    << " W = " << Pm + cavP_ << " W vs H_d " << arcHd_
                    << " W (rel " << (Pm + cavP_)/arcHd_ - 1.0
                    << "); due rate " << r1*(dropVdot_/arcSym_)*dropHliq_ << " W"
                    << endl;
            }
            taFirst = false;
        }
    }
}
