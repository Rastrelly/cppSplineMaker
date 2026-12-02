#include <iostream>
#include <GL/freeglut.h>
#include "splineSolver.h"

bool useEigen = true;

ptVec oglBase = {}, oglSpline = {};
pt oglInterpPoint = {};

void renderChartVector(ptVec& vecRef, double r, double g, double b, int width)
{
	glColor3d(r, g, b);
	glLineWidth(width);

	glBegin(GL_LINE_STRIP);
	for (int i = 0; i < vecRef.size(); ++i)
	{
		glVertex2d(
			vecRef[i].x,
			vecRef[i].y
		);
	}
	glEnd();
}


void drawCrossAtPoint(pt& crossPoint, double miX, double miY,
	double maX, double maY, double r, double g, double b,
	int width)
{
	glColor3d(r, g, b);
	glLineWidth(width);

	glBegin(GL_LINES);

	glVertex2d(miX, crossPoint.y);
	glVertex2d(maX, crossPoint.y);
	glVertex2d(crossPoint.x, miY);
	glVertex2d(crossPoint.x, maY);

	glEnd();
}

void cbDisplay()
{
	glClear(GL_COLOR_BUFFER_BIT);

	glMatrixMode(GL_PROJECTION);
	glLoadIdentity();

	double xMin = 0;
	double xMax = 0;

	double yMin = 0;
	double yMax = 0;

	xMin = oglSpline.front().x;
	xMax = oglSpline.back().x;

	yMin = oglSpline[0].y;
	yMax = oglSpline[0].y;

	for (int i = 0; i < oglSpline.size(); ++i)
	{
		if (oglSpline[i].y < yMin) yMin = oglSpline[i].y;
		if (oglSpline[i].y > yMax) yMax = oglSpline[i].y;
	}

	double diap = yMax - yMin;

	yMin -= 0.5 * diap;
	yMax += 0.5 * diap;

	gluOrtho2D(xMin, xMax, yMin, yMax);

	glMatrixMode(GL_MODELVIEW);
	glLoadIdentity();

	//draw charts
	renderChartVector(oglBase, 1, 0, 0, 1);
	renderChartVector(oglSpline, 0, 1, 1, 2);

	//draw interpolated point
	drawCrossAtPoint(oglInterpPoint, xMin, yMin, xMax, yMax, 0, 0, 1, 1);

	glutSwapBuffers();
}

void makeRandomVector(int vecSize, ptVec& outputVec)
{
	outputVec.clear();
	std::mt19937 gen(time(NULL));
	std::uniform_real_distribution<double> xStepDist(1, 10);
	std::uniform_real_distribution<double> yDist(-100, 100);
	double x = yDist(gen);
	for (int i = 0; i < vecSize; ++i)
	{
		outputVec.push_back(
			{
				x,
				yDist(gen)
			}
		);
		x += xStepDist(gen);
	}
}

int main(int argc, char** argv)
{
	ptVec inputData = {};
	ptVec splineData = {};
	makeRandomVector(6, inputData);
	calcSplinePoints(inputData, splineData, 1000, useEigen);
	std::cout << "+++ INPUT VECTOR +++\n";
	for (pt& cpt : inputData)
	{
		std::cout << cpt.x << "; " << cpt.y << ";\n";
	}

	std::cout << "+++ SPLINE VECTOR +++\n";
	for (pt& cpt : splineData)
	{
		std::cout << cpt.x << "; " << cpt.y << ";\n";
	}

	//get random interp value
	std::mt19937 gen(time(NULL));
	std::uniform_real_distribution<double> xRnd(inputData.front().x, 
												inputData.back().x);
	pt intPt = {0,0};
	intPt.x = xRnd(gen);
	
	splineCoeffVec coeffs = {};
	makeCubSplineCoeffs(inputData, coeffs, useEigen);

	getSplineInterpol(inputData, coeffs, intPt.x, intPt.y);

	std::cout << "Interpolated: x = " << intPt.x << "; y = " << intPt.y << "\n";

	oglInterpPoint = intPt;

	std::cout << "+++ RENDERING +++\n";
	oglBase = inputData;
	oglSpline = splineData;

	glutInit(&argc, argv);
	glutInitWindowSize(800, 600);
	glutCreateWindow("Chart");
	glClearColor(0.0, 0.0, 0.0, 0.0);

	glutDisplayFunc(cbDisplay);

	glutMainLoop();

}