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

#include"fnpf_paddle_grid.h"
#include"lexer.h"
#include"fdm_fnpf.h"
#include"ghostcell.h"
#include"slice.h"
#include"slice4.h"
#include<fstream>
#include<iostream>
#include<cmath>
#include<cstdlib>
#include<algorithm>

using namespace std;

fnpf_paddle_grid::fnpf_paddle_grid(lexer *p, fdm_fnpf *c, ghostcell *pgc)
{
    if(p->B124<=0.0)
    return;

    auto stop = [&](const char *why)
    {
        if(p->mpirank==0)
        cout<<endl<<"!!! B 124 (moving paddle): "<<why<<" !!!"<<endl<<endl;
        pgc->final(true);
        exit(1);
    };

    if(p->B92!=21)
    stop("only with the piston wavemaker B 92 21");
    if(p->A310!=3)
    stop("only with RK3 (A 310 3)");
    if(p->A300>0)
    stop("not on a device (A 300)");
    if(p->G1>0)
    stop("not with mesh refinement (G 1)");
    if(p->X10!=0)
    stop("not with resolved bodies (X 10)");
    if(p->B121==1)
    stop("B 121 is for the fixed paddle; switch it off");

    // the board position: wavemaker.dat, shifted by B 117 as in wave_lib_piston, displacement scaled by B 118
    ifstream file("wavemaker.dat", ios_base::in);
    if(!file)
    stop("no wavemaker.dat");

    double t0,x0;
    while(file>>t0>>x0)
    if(t0>=p->B117)
    {
        tab_t.push_back(t0-p->B117);
        tab_x.push_back(x0);
    }
    if(tab_t.size()<2)
    stop("fewer than two lines of wavemaker.dat after B 117");

    for(size_t q=1;q<tab_x.size();++q)
    tab_x[q] = tab_x[0] + p->B118*(tab_x[q]-tab_x[0]);

    // the domain start and the zone
    int i=0;
    xmin = pgc->globalmin(p->XN[0+p->marge]);
    xs = xmin + p->B124;
    const double xmax = pgc->globalmax(p->XN[p->knox+p->marge]);
    if(xs>=xmax)
    stop("the stretch zone B 124 reaches past the end of the domain");

    double xlo=tab_x[0], xhi=tab_x[0];
    for(double x : tab_x)
    {
        xlo = min(xlo,x);
        xhi = max(xhi,x);
    }
    if(xhi-xmin > 0.5*p->B124 || xlo-xmin < -0.5*p->B124)
    stop("the board moves by more than half the stretch zone B 124: make the zone longer");

    // flat bed in the zone (the columns move over it)
    double bmin=1.0e20, bmax=-1.0e20;
    for(i=0;i<p->knox;++i)
    if(p->XP[i+p->marge]<xs)
    for(int j=0;j<p->knoy;++j)
    {
        bmin = min(bmin,c->bed(i,j));
        bmax = max(bmax,c->bed(i,j));
    }
    bmin = pgc->globalmin(bmin);
    bmax = pgc->globalmax(bmax);
    if(bmax-bmin > 1.0e-6)
    stop("the bed in the stretch zone is not flat");

    nx = p->knox+1+4*p->marge;
    xn0.assign(nx,0.0);
    xp0.assign(nx,0.0);
    vg.assign(nx,0.0);
    for(int q=0;q<nx;++q)
    {
        xn0[q] = p->XN[q];
        xp0[q] = p->XP[q];
    }

    ex = new slice4(p);
    fx = new slice4(p);

    active = true;

    if(p->mpirank==0)
    cout<<"FNPF moving paddle (B 124): stretch zone "<<xmin<<" - "<<xs<<" m, board "<<tab_x[0]<<" m at t = "<<tab_t[0]
        <<" s, between "<<xlo<<" and "<<xhi<<" m"<<endl;
}

double fnpf_paddle_grid::board(double t, double &vel) const
{
    vel = 0.0;

    if(t<=tab_t.front())
    return tab_x.front();

    if(t>=tab_t.back())
    return tab_x.back();

    const size_t q = size_t(upper_bound(tab_t.begin(),tab_t.end(),t) - tab_t.begin());
    const double dt = tab_t[q]-tab_t[q-1];

    vel = (tab_x[q]-tab_x[q-1])/dt;

    return tab_x[q-1] + vel*(t-tab_t[q-1]);
}

void fnpf_paddle_grid::set(lexer *p, ghostcell *pgc, double t)
{
    if(!active || t==tset)
    return;

    tset = t;

    double vb;
    const double xb = board(t,vb);
    const double L = xs-xmin;

    // faces
    for(int q=0;q<nx;++q)
    if(xn0[q]<xs)
    p->XN[q] = xn0[q] + (xb-xmin)*(xs-xn0[q])/L;

    // centres and their velocities
    for(int q=0;q<nx;++q)
    vg[q] = (xp0[q]<xs) ? vb*(xs-xp0[q])/L : 0.0;

    spacing(p);
}

void fnpf_paddle_grid::spacing(lexer *p)
{
    int i;
    const int marge = p->marge;

    for(i=-marge;i<p->knox+marge;++i)
    p->XP[i+marge] = 0.5*(p->XN[i+marge]+p->XN[i+1+marge]);

    for(i=-marge;i<p->knox+marge;++i)
    p->DXN[i+marge] = p->XN[i+1+marge]-p->XN[i+marge];

    for(i=-marge;i<p->knox+marge;++i)
    p->DXP[i+marge] = 0.5*(p->XN[i+2+marge]+p->XN[i+1+marge]) - 0.5*(p->XN[i+1+marge]+p->XN[i+marge]);
}

void fnpf_paddle_grid::gradients(lexer *p, slice &e, slice &f)
{
    if(!active)
    return;

    const int marge = p->marge;

    for(int i=0;i<p->knox;++i)
    for(int j=0;j<p->knoy;++j)
    {
        if(xp0[i+marge]>=xs)
        {
            (*ex)(i,j) = 0.0;
            (*fx)(i,j) = 0.0;
            continue;
        }

        const double d = p->XP[i+1+marge]-p->XP[i-1+marge];
        (*ex)(i,j) = (e(i+1,j)-e(i-1,j))/d;
        (*fx)(i,j) = (f(i+1,j)-f(i-1,j))/d;
    }
}

void fnpf_paddle_grid::add_terms(lexer *p, slice &ek, slice &fk)
{
    if(!active)
    return;

    const int marge = p->marge;

    for(int i=0;i<p->knox;++i)
    if(xp0[i+marge]<xs)
    for(int j=0;j<p->knoy;++j)
    if(p->wet[(i-p->imin)*p->jmax + (j-p->jmin)]==1)
    {
        ek(i,j) += vg[i+marge]*(*ex)(i,j);
        fk(i,j) += vg[i+marge]*(*fx)(i,j);
    }
}
