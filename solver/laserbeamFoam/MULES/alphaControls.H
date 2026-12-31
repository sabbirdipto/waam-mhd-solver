const dictionary& alphaControls = mesh.solverDict(alpha1.name());

label nAlphaCorr(alphaControls.get<label>("nAlphaCorr"));

label nAlphaSubCycles(alphaControls.get<label>("nAlphaSubCycles"));

bool MULESCorr(alphaControls.getOrDefault("MULESCorr", false));

bool alphaApplyPrevCorr
(
    alphaControls.getOrDefault("alphaApplyPrevCorr", false)
);

scalar icAlpha
(
    alphaControls.getOrDefault<scalar>("icAlpha", 0)
);

scalar scAlpha
(
    alphaControls.getOrDefault<scalar>("scAlpha", 0)
);
