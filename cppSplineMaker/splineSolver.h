#pragma once

#include <iostream>
#include <vector>
#include <algorithm>
#include <iterator>
#include <random>
#include <cmath>
#include <ctime>
#include "TGaussSolver.h"
#include "TEigenSolver.h"

struct pt { double x = 0, y = 0; };

typedef std::vector<pt> ptVec;
typedef std::vector<std::vector<double>> splineCoeffVec;


//calculate spline coefficients
void makeCubSplineCoeffs(ptVec& inpDat, splineCoeffVec& coeffs, bool useEigen);

//make a set of spline points
void calcSplinePoints(ptVec& inpDat, ptVec& outpDat, int nPoints, bool useEigen);

//calculate interpolated value
void getSplineInterpol(const ptVec& inpDat, const splineCoeffVec coeffs, double x, double& y);