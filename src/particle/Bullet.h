#pragma once

#include "Hexagonal.h"

class Bullet : public Hexagonal
{
public:
	// A rosette positions each arm relative to the centre of its prism.
	enum class Origin { BoundingBox, Prism };
	Bullet();
	Bullet(const complex &refrIndex, double diameter, double height, double peakHeight,
		   Origin origin = Origin::BoundingBox);

private:
	void SetBaseFacet(Facet &facet);
	void SetPeakFacets(int start, int end, const Point3f *baseFacet,
					   const Point3f &peakPoint);

protected:
	void SetFacetParams() override;
};
