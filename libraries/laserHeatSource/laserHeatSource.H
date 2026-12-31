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

#ifndef laserHeatSource_H
#define laserHeatSource_H

#include "volFields.H"
#include "dictionary.H"
#include "interpolationTable.H"
#include "OFstream.H"
#include "Cloud.H"
#include "laserRayParticle.H"

namespace Foam
{

class laserHeatSource
:
    public IOdictionary
{

        volScalarField deposition_;

        volScalarField laserBoundary_;

        volScalarField errorTrack_;

        volScalarField rayNumber_;

        volScalarField rayQ_;

        volScalarField yDim_;

        const Switch powderSim_;

        const Switch radialPolarHeatSource_;

        wordList laserNames_;

        PtrList<dictionary> laserDicts_;

        PtrList<interpolationTable<vector>> timeVsLaserPosition_;

        PtrList<interpolationTable<scalar>> timeVsLaserPower_;

        List<List<DynamicList<point>>> rayPaths_;

        HashSet<scalar> vtkTimes_;

        boundBox globalBB_;

        void seedRayCloud
        (
            Cloud<laserRayParticle>& cloud,
            const fvMesh& mesh,
            const vector& currentLaserPosition,
            const scalar laserRadius,
            const label N_sub_divisions,
            const label nRadial,
            const label nAngular,
            const vector& V_incident,
            const scalar Radius_Flavour,
            const scalar Q_cond,
            const scalar beam_radius,
            label& nTotalRays
        ) const;

        laserHeatSource(const laserHeatSource&);

        void operator=(const laserHeatSource&);

public:

    TypeName("laserHeatSource");

        laserHeatSource(const fvMesh& mesh);

        virtual ~laserHeatSource()
        {}

        const volScalarField& deposition() const
        {
            return deposition_;
        }

        volScalarField& yDim()
        {
            return yDim_;
        }

        const Switch& powderSim() const
        {
            return powderSim_;
        }

        const Switch& radialPolarHeatSource() const
        {
            return radialPolarHeatSource_;
        }

        void updateDeposition
        (
            const volScalarField& alphaFiltered,
            const volVectorField& nFiltered,
            const volScalarField& resistivity_in
        );

        void updateDeposition
        (
            const volScalarField& alphaFiltered,
            const volVectorField& nFiltered,
            const volScalarField& resistivity_in,
            const label laserID,
            const vector& currentLaserPosition,
            const scalar currentLaserPower,
            const scalar laserRadius,
            const label N_sub_divisions,
            const label nRadial,
            const label nAngular,
            const vector& V_incident,
            const scalar wavelength,
            const scalar e_num_density,
            const scalar dep_cutoff,
            const scalar Radius_Flavour,
            const Switch useLocalSearch,
            const label maxLocalSearch,
            const scalar rayPowerRelTol,
            const label maxRayBounces,
            const word& maxRayBounceAction,
            const scalar nearZeroAbsorptivityTol,
            const boundBox& globalBB
        );

        const boundBox& globalBB() const
        {
            return globalBB_;
        }

        void writeRayPathsToVTK
        (
            const List<DynamicList<point>>& rays,
            const fileName& filename
        );

        void writeRayPathsToVTK();

        void writeRayPathVTKSeriesFile() const;
};

}

#endif
