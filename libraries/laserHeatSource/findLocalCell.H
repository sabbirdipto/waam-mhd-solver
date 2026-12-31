/*
Author
    Philip Cardiff, UCD.
*/

#ifndef findLocalCell_H
#define findLocalCell_H

namespace Foam
{

    label findLocalCell
    (
        const point& p,
        const label seedCellID,
        const polyMesh& mesh,
        const label maxLocalSearch = 100,
        const Switch debug = false
    )
    {

        if (seedCellID < 0 || seedCellID >= mesh.nCells())
        {
            const label cellID = mesh.findCell(p);
            if (debug)
            {
                Pout<< "    Seed cell out of range: use N2 search. "
                    << "Seed ID = " << seedCellID
                    << ", Cell ID = " << cellID << endl;
            }
            return cellID;
        }

        if (mesh.primitiveMesh::pointInCell(p, seedCellID))
        {
            if (debug)
            {
                Pout<< "    Found point in seed cell. Seed ID = " << seedCellID
                    << ", Cell ID = " << seedCellID
                    << endl;
            }
            return seedCellID;
        }

        const labelListList& cellCells = mesh.cellCells();

        SLList<label> toCheck;
        const labelList& seedCellCells = cellCells[seedCellID];
        forAll(seedCellCells, ccI)
        {
            toCheck.append(seedCellCells[ccI]);
        }

        labelHashSet checked;

        label localSearchI = 0;

        while (toCheck.size() > 0)
        {

            const label cellID = toCheck.removeHead();

            if (mesh.pointInCell(p, cellID))
	    {
                if (debug)
                {
                    Pout<< "    local search: found after " << localSearchI
                        << " checks. Seed ID = " << seedCellID
                        << ", Cell ID = " << cellID << endl;
                }
                return cellID;
            }

            checked.insert(cellID);

            const labelList& curCellCells = cellCells[cellID];
            forAll(curCellCells, ccI)
            {
                if (!checked.found(curCellCells[ccI]))
                {
                    toCheck.append(curCellCells[ccI]);
                }
            }

            if (++localSearchI > maxLocalSearch)
            {

                if (debug)
                {
                    Pout<< "    Max number of local searches reached: "
                        << maxLocalSearch << endl;
                }
                break;
            }
        }

        const label cellID = mesh.findCell(p);
        if (debug)
        {
            Pout<< "    Defaults to N2 search. Seed ID = " << seedCellID
                << ", Cell ID = " << cellID << endl;
        }
        return cellID;
    }

}

#endif
