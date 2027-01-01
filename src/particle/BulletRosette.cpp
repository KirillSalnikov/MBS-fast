#include "BulletRosette.h"
#include "Bullet.h"
#include "global.h"

BulletRosette::BulletRosette()
{
	SetSymmetry(M_PI/2, M_PI);
}

BulletRosette::BulletRosette(const complex &refrIndex, double diameter,
							 double height, double peakHeight, bool joinedTips)
	: BulletRosette()
{
	isConcave = true;
	isAggregated = true;

	Init(8, refrIndex);

	// Place a single arm by its prism centre before making the six copies.
	// Keep the component order and the tip offsets of both rosette models.
	Bullet arm(refrIndex, diameter, height, peakHeight, Bullet::Origin::Prism);
	const double centerShift = height / 2 + peakHeight + (joinedTips ? 0.0 : 1.0);
	arm.Move(0, 0, -centerShift);
	arm.Fix();
	std::vector<Particle> bullets(6, arm);
	for (int i = 1; i < 6; ++i)
	{
		bullets[i].Rotate(DegToRad(i < 4 ? 90 * i : 90), 0, 0);
		bullets[i].Fix();
		if (i >= 4)
		{
			bullets[i].Rotate(0, 0, DegToRad(i == 4 ? 90 : 270));
			bullets[i].Fix();
		}
	}

	Concate(bullets);
	m_joinedBulletRosette = joinedTips;
	m_hasConvexComponents = diameter > 0 && height > 0 && peakHeight > 0;

	SetDefaultNormals();
	Reset();
	SetDParams();
	SetDefaultCenters();

	for (int i = 0; i < nFacets; ++i)
	{
		defaultFacets[i].isVisibleIn = false;
		defaultFacets[i].isVisibleOut = false;
		facets[i].isVisibleIn = false;
		facets[i].isVisibleOut = false;
	}
}

void BulletRosette::GetParticalFacetIdRangeByFacetId(int id, int &begin, int &end) const
{
	int patN = id/13;
	begin = patN*13;
	end = begin+13;
}
