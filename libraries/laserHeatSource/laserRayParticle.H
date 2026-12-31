/*---------------------------------------------------------------------------*\
License
    This file is part of laserbeamFoam.

    laserbeamFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    laserbeamFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with laserbeamFoam.  If not, see <http://www.gnu.org/licenses/>.

Author
    Tom Flint, The University of Manchester.
    Philip Cardiff, University College Dublin.

\*---------------------------------------------------------------------------*/

#ifndef laserRayParticle_H
#define laserRayParticle_H

#include "particle.H"
#include "Cloud.H"
#include "volFields.H"
#include "DynamicList.H"
#include "IOstream.H"

namespace Foam
{

class laserRayParticle;

typedef Cloud<laserRayParticle> laserRayParticleCloud;

Ostream& operator<<(Ostream&, const laserRayParticle&);

class laserRayParticle
:
    public particle
{

public:

        vector direction_;

        scalar power_;

        scalar initialPower_;

        scalar dA_;

        label bounceCount_;

        scalar minAbsorptivity_;

        label nearZeroAbsorptivityCount_;

        label globalRayIndex_;

        bool active_;

        DynamicList<point> path_;

    class trackingData
    :
        public particle::trackingData
    {
    public:

            const volScalarField& alphaFiltered_;

            const volVectorField& nFiltered_;

            const volScalarField& resistivity_;

            volScalarField& deposition_;

            volScalarField& rayQ_;

            volScalarField& rayNumber_;

            scalar depCutoff_;

            scalar plasmaFrequency_;

            scalar angularFrequency_;

            scalar rayPowerRelTol_;

            label maxRayBounces_;

            word maxRayBounceAction_;

            scalar nearZeroAbsorptivityTol_;

            label& maxBounceTerminations_;

            scalar& maxBounceResidualPower_;

            scalar& minAbsorptivity_;

            label& nearZeroAbsorptivityCount_;

            label& maxObservedBounces_;

            DynamicList<label>& finishedRayIDs_;
            DynamicList<DynamicList<point>>& finishedRayPaths_;

        trackingData
        (
            const Cloud<laserRayParticle>& cloud,
            const volScalarField& alphaFiltered,
            const volVectorField& nFiltered,
            const volScalarField& resistivity,
            volScalarField& deposition,
            volScalarField& rayQ,
            volScalarField& rayNumber,
            const scalar depCutoff,
            const scalar plasmaFrequency,
            const scalar angularFrequency,
            const scalar rayPowerRelTol,
            const label maxRayBounces,
            const word& maxRayBounceAction,
            const scalar nearZeroAbsorptivityTol,
            label& maxBounceTerminations,
            scalar& maxBounceResidualPower,
            scalar& minAbsorptivity,
            label& nearZeroAbsorptivityCount,
            label& maxObservedBounces,
            DynamicList<label>& finishedRayIDs,
            DynamicList<DynamicList<point>>& finishedRayPaths
        )
        :
            particle::trackingData(cloud),
            alphaFiltered_(alphaFiltered),
            nFiltered_(nFiltered),
            resistivity_(resistivity),
            deposition_(deposition),
            rayQ_(rayQ),
            rayNumber_(rayNumber),
            depCutoff_(depCutoff),
            plasmaFrequency_(plasmaFrequency),
            angularFrequency_(angularFrequency),
            rayPowerRelTol_(rayPowerRelTol),
            maxRayBounces_(maxRayBounces),
            maxRayBounceAction_(maxRayBounceAction),
            nearZeroAbsorptivityTol_(nearZeroAbsorptivityTol),
            maxBounceTerminations_(maxBounceTerminations),
            maxBounceResidualPower_(maxBounceResidualPower),
            minAbsorptivity_(minAbsorptivity),
            nearZeroAbsorptivityCount_(nearZeroAbsorptivityCount),
            maxObservedBounces_(maxObservedBounces),
            finishedRayIDs_(finishedRayIDs),
            finishedRayPaths_(finishedRayPaths)
        {}
    };

        TypeName("laserRayParticle");

        laserRayParticle
        (
            const polyMesh& mesh,
            const vector& position,
            const label cellI,
            const vector& direction,
            const scalar power,
            const scalar dA,
            const label globalRayIndex
        );

        laserRayParticle
        (
            const polyMesh& mesh,
            Istream& is,
            bool readFields = true,
            bool newFormat = true
        );

        autoPtr<particle> clone() const
        {
            return autoPtr<particle>(new laserRayParticle(*this));
        }

        class iNew
        {
            const polyMesh& mesh_;

        public:

            iNew(const polyMesh& mesh)
            :
                mesh_(mesh)
            {}

            autoPtr<laserRayParticle> operator()(Istream& is) const
            {
                return autoPtr<laserRayParticle>
                (
                    new laserRayParticle(mesh_, is, true)
                );
            }
        };

    virtual ~laserRayParticle() = default;

        bool move(Cloud<laserRayParticle>& cloud, trackingData& td, const scalar trackTime);

        bool hitPatch(Cloud<laserRayParticle>& cloud, trackingData& td);

        void hitProcessorPatch
        (
            Cloud<laserRayParticle>& cloud,
            trackingData& td
        );

        void hitWallPatch
        (
            Cloud<laserRayParticle>& cloud,
            trackingData& td
        );

        static scalar computeFresnelAbsorptivity
        (
            const vector& rayDirection,
            const vector& surfaceNormal,
            const scalar plasmaFrequency,
            const scalar angularFrequency,
            const scalar resistivity
        );

        static void readFields(Cloud<laserRayParticle>& cloud);
        static void writeFields(const Cloud<laserRayParticle>& cloud);

        friend Ostream& operator<<
        (
            Ostream& os,
            const laserRayParticle& p
        );
};

}

#endif
