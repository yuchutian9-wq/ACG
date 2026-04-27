#pragma once

#include "Core.h"
#include <random>
#include <algorithm>

#define PI 3.1415926f
struct Vec2
{
	float x, y;

	Vec2(float _x = 0.0f, float _y = 0.0f) : x(_x), y(_y) {}
};

class Sampler
{
public:
	virtual float next() = 0;
};

class MTRandom : public Sampler
{
public:
	std::mt19937 generator;
	std::uniform_real_distribution<float> dist;
	MTRandom(unsigned int seed = 1) : dist(0.0f, 1.0f)
	{
		generator.seed(seed);
	}
	float next()
	{
		return dist(generator);
	}
};

// Note all of these distributions assume z-up coordinate system
class SamplingDistributions
{
public:
	static float powerHeuristic(float f, float g)
	{
		float f2 = f * f;
		float g2 = g * g;
		float denom = f2 + g2;
		if (denom > 1e-6f)
		{
			return f2 / denom;
		}
		else
		{
			return 0.0f;
		}
	}

	//MIS
	static Vec3 uniformSampleHemisphere(float r1, float r2)
	{
		float phi = 2.0f * PI * r1;
		float z = r2;
		float r = sqrtf(std::max(0.0f, 1.0f - z * z));
		float x = cosf(phi) * r;
		float y = sinf(phi) * r;
		return Vec3(x, y, z);
	}
	static float uniformHemispherePDF(const Vec3 wi)
	{
		return 1.0f / (2.0f * PI);
	}
	static Vec3 cosineSampleHemisphere(float r1, float r2)             //x = cos(phi)*sqrt(r2), y = sin(phi)*sqrt(r2), z = sqrt(1-r2)
	{
		float phi = 2.0f * PI * r1;
		float x = cosf(phi) * sqrtf(r2);
		float y = sinf(phi) * sqrtf(r2);
		float z = sqrtf(1.0f - r2);

		return Vec3(x, y, z);
	}
	static float cosineHemispherePDF(const Vec3 wi)
	{
		return std::max(0.0f, wi.z) / PI;
	}
	static Vec3 uniformSampleSphere(float r1, float r2)
	{
		float z = 1.0f - 2.0f * r1;
		float r = sqrtf(std::max(0.0f, 1.0f - z * z));
		float phi = 2.0f * PI * r2;

		return Vec3(r * cosf(phi), r * sinf(phi), z);
	}
	static float uniformSpherePDF(const Vec3& wi)
	{
		return 1.0f / (4.0f * PI);
	}
};

struct B1D 
{
    std::vector<float> cdf;
    float sum;

    B1D() : sum(0) {}

    void init(const float* f, int n) 
    {
        cdf.resize(n + 1);
        cdf[0] = 0;
        for (int i = 0; i < n; i++) 
        {
            cdf[i + 1] = cdf[i] + f[i];
        }
        sum = cdf[n];
        if (sum > 0.0f) 
        {
            for (int i = 0; i <= n; i++) cdf[i] /= sum;
        }
    }
    int sample(float u, float& pdf) const 
    {
        auto it = std::upper_bound(cdf.begin(), cdf.end(), u);

        int index = (int)std::distance(cdf.begin(), it) - 1;







        index = std::max(0, std::min(index, (int)cdf.size() - 2));

        float width = cdf[index + 1] - cdf[index];
        pdf = width * (cdf.size() - 1);


        return index;
    }
};

class B2D
{
public:
    std::vector<B1D> eachConditional;
    B1D map2D;

    void init(const float* data, int w, int h) 
    {
        eachConditional.resize(h);
        std::vector<float> rowIntegrals(h);

        for (int v = 0; v < h; v++) 
        {
            eachConditional[v].init(&data[v * w], w);
            rowIntegrals[v] = eachConditional[v].sum;
        }

        map2D.init(&rowIntegrals[0], h);
    }

    Vec2 sample(float u1, float u2, float& pdf) const 
	{
		float pdfV;
		float pdfU;
        int v = map2D.sample(u2, pdfV);
        int u = eachConditional[v].sample(u1, pdfU);


        pdf = pdfU * pdfV;
        return Vec2((float)u / eachConditional[v].cdf.size(), (float)v / map2D.cdf.size());
    }
};