#include "splineSolver.h"

void SMlog(std::string logText)
{
	std::cout << logText << std::endl;
}


void makeCubSplineCoeffs(ptVec& inpDat, splineCoeffVec& coeffs, bool useEigen)
{
	SMlog("Making coeff search preps...");
	int l = inpDat.size();
	coeffs.clear();
	coeffs.resize(4);
	//a
	SMlog("Starting calculating A...");
	for (int i = 0; i < l; ++i)
		coeffs[0].push_back(inpDat[i].y);
	//c
	SMlog("Starting calculating C...");
	//need to make a system for c
	//get intermediate h
	SMlog(" - Defining H...\n");
	std::vector<double> h(l);
	h[0] = 0;
	for (int i = 1; i < l; ++i)
		h[i] = inpDat[i].x - inpDat[i - 1].x;
	//now make system for calculating c
	int sysSize = l - 2;
	splineCoeffVec cSetup(sysSize);

	SMlog(" - Building cSetup...\n");
	std::cout << " - cSetup size = " << sysSize << "\n";
	std::cout << " - H size = " << h.size() << "\n";
	for (int i = 0; i < sysSize; ++i)
	{
		cSetup[i].resize(sysSize + 1);
		for (int j = 0; j < cSetup[i].size(); ++j) cSetup[i][j] = 0;

		cSetup[i].back() = 3 * (((inpDat[i + 2].y - inpDat[i + 1].y) / h[i + 2]) -
			((inpDat[i + 1].y - inpDat[i].y) / h[i + 1]));

		std::cout << " -  - Section " << i << " at " << i + 1 << ", " << i + 2 << "\n";

		if (i - 1 >= 0)
			cSetup[i][i - 1] = h[i + 1];
		if (i < sysSize)
			cSetup[i][i] = 2 * (h[i + 1] + h[i + 2]);
		if (i + 1 < sysSize)
			cSetup[i][i + 1] = h[i + 2];
	}

	std::cout << " - cSetup built: \n";
	for (int i = 0; i < cSetup.size(); ++i)
	{
		std::cout << " - - " << i << "] ";
		for (int j = 0; j < cSetup[i].size(); ++j)
		{
			std::cout << "(" << j << ")" << cSetup[i][j] << " ";
		}
		std::cout << "\n";
	}

	std::cout << " - Running Gauss...\n";
	std::vector<double> cRoots = {};

	if (!useEigen)
	{
		TGaussSolver CFinder(cSetup);
		CFinder.solve();
		CFinder.returnRoots(cRoots);
	}
	else
	{
		TEigenSolver CFinder(cSetup);
		CFinder.returnRoots(cRoots);
	}

	std::cout << " - Roots found: ";
	for (double cr : cRoots)
		std::cout << cr << "; ";
	std::cout << "\n";

	coeffs[2].push_back(0);

	for (int i = 0; i < cRoots.size(); ++i)
	{
		coeffs[2].push_back(cRoots[i]);
	}

	coeffs[2].push_back(0);

	//d
	std::cout << "Starting calculating D...\n";
	coeffs[3].push_back(0);
	for (int i = 1; i < l; ++i)
	{
		coeffs[3].push_back((coeffs[2][i] - coeffs[2][i - 1]) / (3 * h[i]));
	}

	//b
	std::cout << "Starting calculating B...\n";
	coeffs[1].push_back(0);
	for (int i = 1; i < l; ++i)
	{
		coeffs[1].push_back
		(
			((inpDat[i].y - inpDat[i - 1].y) / h[i]) + coeffs[2][i] * h[i] - coeffs[3][i] * pow(h[i], 2)
		);
	}
	std::cout << "Coeff matrix complete!\n";
	for (int i = 0; i < coeffs.size(); ++i)
	{
		std::cout << i << "] ";
		for (int j = 0; j < coeffs[i].size(); ++j)
		{
			std::cout << "(" << j << ")" << coeffs[i][j] << " ";
		}
		std::cout << "\n";
	}
}

void calcSplinePoints(ptVec& inpDat, ptVec& outpDat, int nPoints, bool useEigen)
{
	splineCoeffVec coeffs = {};
	outpDat.clear();
	makeCubSplineCoeffs(inpDat, coeffs, useEigen);
	double x1 = inpDat.front().x;
	double x2 = inpDat.back().x;
	double step = (x2 - x1) / (nPoints - 1);

	for (int i = 0; i < nPoints; ++i)
	{
		double cx = x1 + i * step;
		//find spline section index
		int ind = inpDat.size() - 1;
		for (int j = 1; j < inpDat.size(); ++j)
		{
			if (inpDat[j].x >= cx)
			{
				ind = j;
				break;
			}
		}
		double cy = coeffs[0][ind] +						//a
			coeffs[1][ind] * (cx - inpDat[ind].x) +			//b
			coeffs[2][ind] * pow(cx - inpDat[ind].x, 2) +	//c
			coeffs[3][ind] * pow(cx - inpDat[ind].x, 3);	//d	
		outpDat.push_back({ cx,cy });
	}
}

//calculate interpolated value
void getSplineInterpol(const ptVec& inpDat, const splineCoeffVec coeffs, double x, double& y)
{
	//find spline section index
	int ind = inpDat.size() - 1;
	for (int j = 1; j < inpDat.size(); ++j)
	{
		if (inpDat[j].x >= x)
		{
			ind = j;
			break;
		}
	}

	//get y
	y = coeffs[0][ind] +								//a
		coeffs[1][ind] * (x - inpDat[ind].x) +			//b
		coeffs[2][ind] * pow(x - inpDat[ind].x, 2) +	//c
		coeffs[3][ind] * pow(x - inpDat[ind].x, 3);		//d	
}

