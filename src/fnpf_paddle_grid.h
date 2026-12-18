/*--------------------------------------------------------------------
REEF3D
Copyright 2008-2026 Hans Bihs

This file is part of REEF3D.

REEF3D is free software; you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, see <http://www.gnu.org/licenses/>.
--------------------------------------------------------------------*/

#ifndef FNPF_PADDLE_GRID_H_
#define FNPF_PADDLE_GRID_H_

#include<vector>

class lexer;
class fdm_fnpf;
class ghostcell;
class slice;
class slice4;

// B 124 xs: moving piston paddle for FNPF (B 92 21). The grid follows the measured board position X(t) of
// wavemaker.dat in a stretch zone at the paddle: a node at the original position x0 moves to
//     x = x0 + (X(t) - xmin)*(xs - x0)/(xs - xmin)        for x0 < xs, unchanged beyond xs,
// where xmin is the start of the DIVEMesh domain. The first face of the domain is always on the board, so the
// paddle velocity of B 92 21 (dPhi/dx = dX/dt over the wetted depth) is applied where the board is, with no
// small-stroke expansion (B 113, B 119). The Laplace equation needs only the current node positions (the
// x spacings are read at every stage). eta and Fifsf are carried by the moving nodes, so the free-surface
// conditions get the grid-motion terms  d/dt|node = d/dt|x + xg*d/dx,  xg the node velocity.
class fnpf_paddle_grid
{
public:
    fnpf_paddle_grid(lexer*, fdm_fnpf*, ghostcell*);

    bool on() const {return active;}

    // moves the nodes to the board position at time t and stores the node velocities
    void set(lexer*, ghostcell*, double t);

    // central x-derivatives of the stage values e, f in the zone (after the stage's grid is set)
    void gradients(lexer*, slice &e, slice &f);

    // the grid-motion terms of the free-surface conditions: ek += xg*e_x, fk += xg*f_x
    void add_terms(lexer*, slice &ek, slice &fk);

private:
    double board(double t, double &vel) const;
    void spacing(lexer*);

    bool active=false;
    double xs=0.0, xmin=0.0;
    std::vector<double> tab_t, tab_x;     // wavemaker.dat after the B 117 shift
    std::vector<double> xn0;              // original nodes (faces), local array index IP
    std::vector<double> xp0;              // original cell centres
    std::vector<double> vg;               // node (cell centre) velocity of the current stage
    slice4 *ex=nullptr, *fx=nullptr;      // central derivatives of the stage values
    int nx=0;
    double tset=-1.0e30;
};

#endif
