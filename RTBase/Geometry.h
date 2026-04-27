#pragma once

#include "Core.h"
#include "Sampling.h"


class Sampler;

class Ray
{
public:
	Vec3 o;
	Vec3 dir;
	Vec3 invDir;
	Ray()
	{
	}
	Ray(Vec3 _o, Vec3 _d)
	{
		init(_o, _d);
	}
	void init(Vec3 _o, Vec3 _d)
	{
		o = _o;
		dir = _d;
		invDir = Vec3(1.0f / dir.x, 1.0f / dir.y, 1.0f / dir.z);
	}
	Vec3 at(const float t) const
	{
		return (o + (dir * t));
	}
};

class Plane
{
public:
	Vec3 n;
	float d;
	void init(Vec3& _n, float _d)
	{
		n = _n;
		d = _d;
	}
	// Add code here

	bool rayIntersect(Ray& r, float& t)
	{
		float angle = n.dot(r.dir);
		if (fabsf(angle) > 1e-6f)
		{
			float tTemp = -(n.dot(r.o) + d) / angle;
			if (tTemp >= 0)
			{
				t = tTemp;
				return true;
			}
		}
		return false;
	}
};

#define EPSILON 0.001f

class Triangle
{
public:
	Vertex vertices[3];
	Vec3 e1; // Edge 1
	Vec3 e2; // Edge 2
	Vec3 n; // Geometric Normal
	float area; // Triangle area
	float d; // For ray triangle if needed
	unsigned int materialIndex;
	void init(Vertex v0, Vertex v1, Vertex v2, unsigned int _materialIndex)
	{
		materialIndex = _materialIndex;
		vertices[0] = v0;
		vertices[1] = v1;
		vertices[2] = v2;
		e1 = vertices[2].p - vertices[1].p;
		e2 = vertices[0].p - vertices[2].p;
		n = e1.cross(e2).normalize();
		area = e1.cross(e2).length() * 0.5f;
		d = Dot(n, vertices[0].p);
	}
	Vec3 centre() const
	{
		return (vertices[0].p + vertices[1].p + vertices[2].p) / 3.0f;
	}
	// Add code here
	bool rayIntersect(const Ray& r, float& t, float& u, float& v) const
	{
		Vec3 edge1 = vertices[1].p - vertices[0].p;
		Vec3 edge2 = vertices[2].p - vertices[0].p;

		Vec3 pvec = r.dir.cross(edge2);
		float det = edge1.dot(pvec);

		if (fabsf(det) < 1e-6f) return false;
		float invDet = 1.0f / det;

		Vec3 tvec = r.o - vertices[0].p;
		u = tvec.dot(pvec) * invDet;

		if (u < 0.0f || u > 1.0f) 
		{
			return false;
		}
			
		Vec3 qvec = tvec.cross(edge1);
		v = r.dir.dot(qvec) * invDet;
		if (v < 0.0f || u + v > 1.0f)
		{
			return false;
		}
		float tTemp = edge2.dot(qvec) * invDet;

		if (tTemp > EPSILON)
		{
			t = tTemp;
			return true;
		}
		return false;
	}
	void interpolateAttributes(const float alpha, const float beta, const float gamma, Vec3& interpolatedNormal, float& interpolatedU, float& interpolatedV) const
	{
		interpolatedNormal = vertices[0].normal * alpha + vertices[1].normal * beta + vertices[2].normal * gamma;
		interpolatedNormal = interpolatedNormal.normalize();
		interpolatedU = vertices[0].u * alpha + vertices[1].u * beta + vertices[2].u * gamma;
		interpolatedV = vertices[0].v * alpha + vertices[1].v * beta + vertices[2].v * gamma;
	}
	// Add code here
	Vec3 sample(Sampler* sampler, float& pdf)
	{
		float r1 = sampler->next();
		float r2 = sampler->next();

		//Barycentric Coordinates
		float su = sqrtf(r1);
		float b0 = 1.0f - su;
		float b1 = r2 * su;
		float b2 = 1.0f - b0 - b1;

		if (area > 0.0f)
		{
			pdf = 1.0f / area;
		}
		else
		{
			pdf = 0.0f;
		}

		return vertices[0].p * b0 + vertices[1].p * b1 + vertices[2].p * b2;
	}
	Vec3 gNormal()
	{
		if (Dot(vertices[0].normal, n) > 0.0f)
		{
			return n * 1.0f;
		}
		else
		{
			return n * -1.0f;
		}
	}
};

class AABB
{
public:
	Vec3 max;
	Vec3 min;
	AABB()
	{
		reset();
	}
	void reset()
	{
		max = Vec3(-FLT_MAX, -FLT_MAX, -FLT_MAX);
		min = Vec3(FLT_MAX, FLT_MAX, FLT_MAX);
	}
	void extend(const Vec3 p)
	{
		max = Max(max, p);
		min = Min(min, p);
	}
	// Add code here
	bool rayAABB(const Ray& r, float& t)
	{
		float tentry = -FLT_MAX;
		float texit = FLT_MAX;

		for (int i = 0; i < 3; i++)
		{
			float t1 = (min.coords[i] - r.o.coords[i]) * r.invDir.coords[i];
			float t2 = (max.coords[i] - r.o.coords[i]) * r.invDir.coords[i];

			tentry = std::max(tentry, std::min(t1, t2));
			texit = std::min(texit, std::max(t1, t2));
		}

		if (tentry <= texit && texit >= 0.0f) 
		{
			t = tentry;
			return true;
		}
		return false;
	}
	// Add code here
	bool rayAABB(const Ray& r)
	{
		float tentry = -FLT_MAX;
		float texit = FLT_MAX;

		for (int i = 0; i < 3; i++)
		{
			float t1 = (min.coords[i] - r.o.coords[i]) * r.invDir.coords[i];
			float t2 = (max.coords[i] - r.o.coords[i]) * r.invDir.coords[i];

			tentry = std::max(tentry, std::min(t1, t2));
			texit = std::min(texit, std::max(t1, t2));
		}
		return (tentry <= texit && texit >= 0.0f);
	}
	// Add code here
	float area()
	{
		Vec3 size = max - min;
		return ((size.x * size.y) + (size.y * size.z) + (size.x * size.z)) * 2.0f;
	}
};

class Sphere
{
public:
	Vec3 centre;
	float radius;
	void init(Vec3& _centre, float _radius)
	{
		centre = _centre;
		radius = _radius;
	}
	// Add code here
	bool rayIntersect(Ray& r, float& t)
	{
		//at ^ 2 + bt + c = 0
		Vec3 L = r.o - centre;

		float a = r.dir.dot(r.dir);
		float b = 2.0f * r.dir.dot(L);
		float c = L.dot(L) - (radius * radius);
		float fangcheng = b * b - 4.0f * a * c;

		if (fangcheng < 0.0f) return false;   // b2-4ac


		float sqrtD = sqrtf(fangcheng);
		float t0 = (-b - sqrtD) / (2.0f * a);
		float t1 = (-b + sqrtD) / (2.0f * a);

		if (t0 > EPSILON)
		{
			t = t0;
			return true;
		}
		if (t1 > EPSILON)
		{
			t = t1;
			return true;
		}



		return false;
	}
};

struct IntersectionData
{
	unsigned int ID;
	float t;
	float alpha;
	float beta;
	float gamma;
};

#define MAXNODE_TRIANGLES 8
#define TRAVERSE_COST 1.0f
#define TRIANGLE_COST 2.0f
#define BUILD_BINS 32

class BVHNode
{
public:
	AABB bounds;
	BVHNode* r;
	BVHNode* l;
	// This can store an offset and number of triangles in a global triangle list for example
	// But you can store this however you want!
	 unsigned int offset;
	 unsigned char num;
	std::vector<Triangle> nodeTriangles;

	BVHNode()
	{
		r = NULL;
		l = NULL;
		offset = 0;
        num = 0;
	}
	// Note there are several options for how to implement the build method. Update this as required
	void build(std::vector<Triangle>& inputTriangles, std::vector<Triangle>& outputTriangles)
	{
		//AABB
		for (auto& tri : inputTriangles) 
		{
			bounds.extend(tri.vertices[0].p);
			bounds.extend(tri.vertices[1].p);
			bounds.extend(tri.vertices[2].p);
		}

		if (inputTriangles.size() <= MAXNODE_TRIANGLES) 
		{
			this->offset = (unsigned int)outputTriangles.size();
			this->num = (unsigned char)inputTriangles.size();


			for (auto& tri : inputTriangles) 
			{
				outputTriangles.push_back(tri);
			}
			return;
		}

		float bestCost = (float)inputTriangles.size() * TRIANGLE_COST; 
		int bestAxis = -1;
		float bestSplitPos = 0;
		float totalArea = bounds.area();


		for (int axis = 0; axis < 3; axis++) 
		{
			float start = bounds.min.coords[axis];
			float stop = bounds.max.coords[axis];
			if (stop - start < 0.0001f) continue;

			float step = (stop - start) / BUILD_BINS;
			for (int i = 1; i < BUILD_BINS; i++) 
			{
				
				float testPos = start + i * step;

				AABB leftBox;
				AABB rightBox;

				int leftCount = 0;
				int rightCount = 0;

				for (auto& tri : inputTriangles) 
				{
					if (tri.centre().coords[axis] < testPos) 
					{
						leftBox.extend(tri.vertices[0].p);
						leftBox.extend(tri.vertices[1].p);
						leftBox.extend(tri.vertices[2].p);
						leftCount++;
					}
					else 
					{
						rightBox.extend(tri.vertices[0].p);
						rightBox.extend(tri.vertices[1].p);
						rightBox.extend(tri.vertices[2].p);
						rightCount++;
					}
				}

				if (leftCount == 0 || rightCount == 0) continue;

				//Cost = C_trav + (AreaL / AreaP) * NL * C_isect + (AreaR / AreaP) * NR * C_isect
				float nowCost = TRAVERSE_COST +(leftBox.area() / totalArea) * leftCount * TRIANGLE_COST +(rightBox.area() / totalArea) * rightCount * TRIANGLE_COST;

				if (nowCost < bestCost) 
				{
					bestCost = nowCost;
					bestAxis = axis;
					bestSplitPos = testPos;
				}
			}
		}

		if (bestAxis == -1) 
		{
			this->offset = (unsigned int)outputTriangles.size();
			this->num = (unsigned char)inputTriangles.size();
			for (auto& tri : inputTriangles)
			{
				outputTriangles.push_back(tri);
			}
			return;
		}

		l = new BVHNode();
		r = new BVHNode();
		std::vector<Triangle> leftTris, rightTris;

		for (auto& tri : inputTriangles) 
		{
			if (tri.centre().coords[bestAxis] < bestSplitPos) 
			{
				leftTris.push_back(tri);
			}
			else 
			{
				rightTris.push_back(tri);
			}
		}

		l->build(leftTris, outputTriangles);
		r->build(rightTris, outputTriangles);

	}
	void traverse(const Ray& ray, const std::vector<Triangle>& triangles, IntersectionData& intersection)
	{
		float tBox;
		if (!bounds.rayAABB(ray, tBox) || tBox >= intersection.t)
		{
			return;
		}

		if (l == NULL && r == NULL)
		{
			for (unsigned int i = 0; i < num; i++)
			{
				float t, u, v;
				const Triangle& tri = triangles[offset + i];
				if (tri.rayIntersect(ray, t, u, v))
				{
					if (t < intersection.t)
					{
						intersection.t = t;
						intersection.alpha = 1.0f - u - v;
						intersection.beta = u;
						intersection.gamma = v;
						intersection.ID = offset + i;
					}
				}
			}
		}
		else
		{
			if (l) l->traverse(ray, triangles, intersection);
			if (r) r->traverse(ray, triangles, intersection);
		}
	}
	IntersectionData traverse(const Ray& ray, const std::vector<Triangle>& triangles)
	{
		IntersectionData intersection;
		intersection.t = FLT_MAX;
		traverse(ray, triangles, intersection);
		return intersection;
	}
	bool traverseVisible(const Ray& ray, const std::vector<Triangle>& triangles, const float maxT)
	{
			float tBox;
			if (!bounds.rayAABB(ray, tBox) || tBox >= maxT) return false;

			if (l == NULL && r == NULL)
			{
				for (unsigned int i = 0; i < num; i++)
				{
					const Triangle& tri = triangles[offset + i];
					float t, u, v;



					if (tri.rayIntersect(ray, t, u, v))
					{
						if (t < maxT && t > EPSILON) return true;
					}
				}
				return false;
			}
			if (l && l->traverseVisible(ray, triangles, maxT)) return true;
			if (r && r->traverseVisible(ray, triangles, maxT)) return true;



			return false;
	}
};
