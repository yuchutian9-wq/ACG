#pragma once

#include "Core.h"
#include "Imaging.h"
#include "Sampling.h"

#pragma warning( disable : 4244)
#pragma warning( disable : 4305) // Double to float

class BSDF;

class ShadingData
{
public:
	Vec3 x;
	Vec3 wo;
	Vec3 sNormal;
	Vec3 gNormal;
	float tu;
	float tv;
	Frame frame;
	BSDF* bsdf;
	float t;
	ShadingData() {}
	ShadingData(Vec3 _x, Vec3 n)
	{
		x = _x;
		gNormal = n;
		sNormal = n;
		bsdf = NULL;
	}
};

class ShadingHelper
{
public:
	static float fresnelDielectric(float cosThetaI, float iorInt, float iorExt)
	{
		float cosTheta = std::max(-1.0f, std::min(1.0f, cosThetaI));
		float n1 = iorExt;
		float n2 = iorInt;

		if (cosTheta < 0.0f)
		{
			float temp = n1;
			n1 = n2;
			n2 = temp;
			cosTheta = -cosTheta;
		}

		float sinThetaT = (n1 / n2) * sqrtf(std::max(0.0f, 1.0f - cosTheta * cosTheta));

		if (sinThetaT >= 1.0f)
		{
			return 1.0f; //Full
		}
		else 
		{
			float cosThetaT = sqrtf(std::max(0.0f, 1.0f - sinThetaT * sinThetaT));
			float rs = (n1 * cosTheta - n2 * cosThetaT) / (n1 * cosTheta + n2 * cosThetaT);
			float rp = (n2 * cosTheta - n1 * cosThetaT) / (n2 * cosTheta + n1 * cosThetaT);
			return (rs * rs + rp * rp) * 0.5f;
		}
	}
	static Colour fresnelConductor(float cosTheta, Colour eta, Colour k)
	{
		float c2 = cosTheta * cosTheta;
		float s2 = 1.0f - c2;
		Colour e2 = eta * eta;
		Colour k2 = k * k;

		Colour t = e2 - k2 - Colour(s2, s2, s2);
		Colour a2b2 = (t * t + e2 * k2 * 4.0f);
		a2b2.r = sqrtf(a2b2.r); 
		a2b2.g = sqrtf(a2b2.g); 
		a2b2.b = sqrtf(a2b2.b);

		Colour a = (a2b2 + t) * 0.5f;
		a.r = sqrtf(std::max(0.0f, a.r)); a.g = sqrtf(std::max(0.0f, a.g)); a.b = sqrtf(std::max(0.0f, a.b));

		Colour rs = (a2b2 + Colour(c2, c2, c2) - a * (2.0f * cosTheta)) / (a2b2 + Colour(c2, c2, c2) + a * (2.0f * cosTheta));
		Colour rp = (a2b2 * c2 + Colour(s2 * s2, s2 * s2, s2 * s2) - a * (2.0f * cosTheta * s2)) / (a2b2 * c2 + Colour(s2 * s2, s2 * s2, s2 * s2) + a * (2.0f * cosTheta * s2));
		return (rs + rp) * 0.5f;
	}
	static float lambdaGGX(Vec3 w, float alpha)
	{
		float cosTheta = fabsf(w.z);
		if (cosTheta < 1e-6f)
		{
			return 0.0f;
		}
		float a2 = alpha * alpha;
		float tanTheta2 = (1.0f - cosTheta * cosTheta) / (cosTheta * cosTheta);
		return 0.5f * (-1.0f + sqrtf(1.0f + a2 * tanTheta2));
	}



	static float Gggx(Vec3 wi, Vec3 wo, float alpha)
	{
		return 1.0f / (1.0f + lambdaGGX(wi, alpha) + lambdaGGX(wo, alpha));
	}



	static float Dggx(Vec3 h, float alpha)
	{
		if (h.z <= 0.0f)
		{
			return 0.0f;
		}


		float a2 = alpha * alpha;
		float cosTheta = h.z;
		float cosThetafang = cosTheta * cosTheta;
		float tanThetafang = (1.0f - cosThetafang) / cosThetafang;
		float denom = M_PI * cosThetafang * cosThetafang * (a2 + tanThetafang) * (a2 + tanThetafang);
		return a2 / denom;
	}
};

class BSDF
{
public:
	Colour emission;
	virtual Vec3 sample(const ShadingData& shadingData, Sampler* sampler, Colour& reflectedColour, float& pdf) = 0;
	virtual Colour evaluate(const ShadingData& shadingData, const Vec3& wi) = 0;
	virtual float PDF(const ShadingData& shadingData, const Vec3& wi) = 0;
	virtual bool isPureSpecular() = 0;
	virtual bool isTwoSided() = 0;
	bool isLight()
	{
		if (emission.Lum() > 0.0f)
		{
			return true;
		}
		else
		{
			return false;
		}
	}
	void addLight(Colour _emission)
	{
		emission = _emission;
	}
	Colour emit(const ShadingData& shadingData, const Vec3& wi)
	{
		return emission;
	}
	virtual float mask(const ShadingData& shadingData) = 0;
};


class DiffuseBSDF : public BSDF
{
public:
	Texture* albedo;
	DiffuseBSDF() = default;
	DiffuseBSDF(Texture* _albedo)
	{
		albedo = _albedo;
	}
	Vec3 sample(const ShadingData& shadingData, Sampler* sampler, Colour& reflectedColour, float& pdf)
	{
		// Add correct sampling code here
		Vec3 wiLocal = SamplingDistributions::cosineSampleHemisphere(sampler->next(), sampler->next());

		pdf = SamplingDistributions::cosineHemispherePDF(wiLocal);
		reflectedColour = albedo->sample(shadingData.tu, shadingData.tv) / M_PI;
		Vec3 wi = shadingData.frame.toWorld(wiLocal);
		return wi;
	}
	Colour evaluate(const ShadingData& shadingData, const Vec3& wi)
	{
		return albedo->sample(shadingData.tu, shadingData.tv) / M_PI;
	}
	float PDF(const ShadingData& shadingData, const Vec3& wi)
	{
		Vec3 wiLocal = shadingData.frame.toLocal(wi);
		return SamplingDistributions::cosineHemispherePDF(wiLocal);
	}
	bool isPureSpecular()
	{
		return false;
	}
	bool isTwoSided()
	{
		return true;
	}
	float mask(const ShadingData& shadingData)
	{
		return albedo->sampleAlpha(shadingData.tu, shadingData.tv);
	}
};

class MirrorBSDF : public BSDF
{
public:
	Texture* albedo;
	MirrorBSDF() = default;
	MirrorBSDF(Texture* _albedo)
	{
		albedo = _albedo;
	}
	Vec3 sample(const ShadingData& shadingData, Sampler* sampler, Colour& reflectedColour, float& pdf)
	{
		Vec3 woLocal = shadingData.frame.toLocal(shadingData.wo);
		Vec3 wiLocal(-woLocal.x, -woLocal.y, woLocal.z);
		pdf = 1.0f;
		reflectedColour = albedo->sample(shadingData.tu, shadingData.tv) / fabsf(wiLocal.z);
		return shadingData.frame.toWorld(wiLocal);
	}
	Colour evaluate(const ShadingData& shadingData, const Vec3& wi) 
	{ 
		return Colour(0, 0, 0);
	}


	float PDF(const ShadingData& shadingData, const Vec3& wi) 
	{ 
		return 0.0f; 
	}
	bool isPureSpecular()
	{
		return true;
	}
	bool isTwoSided()
	{
		return true;
	}
	float mask(const ShadingData& shadingData)
	{
		return albedo->sampleAlpha(shadingData.tu, shadingData.tv);
	}
};


class ConductorBSDF : public BSDF
{
public:
	Texture* albedo;
	Colour eta;
	Colour k;
	float alpha;
	ConductorBSDF() = default;
	ConductorBSDF(Texture* _albedo, Colour _eta, Colour _k, float roughness)
	{
		albedo = _albedo;
		eta = _eta;
		k = _k;
		alpha = 1.6214f * sqrtf(roughness);
	}
	Vec3 sample(const ShadingData& shadingData, Sampler* sampler, Colour& reflectedColour, float& pdf)
	{
		float r1 = sampler->next();
		float r2 = sampler->next();



		float thetaM = atanf(alpha * sqrtf(r1) / sqrtf(1.0f - r1));
		float phiM = 2.0f * M_PI * r2;



		Vec3 mLocal(sinf(thetaM) * cosf(phiM), sinf(thetaM) * sinf(phiM), cosf(thetaM));
		Vec3 woLocal = shadingData.frame.toLocal(shadingData.wo);
		Vec3 wiLocal = -woLocal + mLocal * (2.0f * Dot(woLocal, mLocal));

		if (wiLocal.z <= 0.0f) 
		{ 
			pdf = 0.0f; 
			return Vec3(0, 0, 0); 
		}

		Vec3 wiWorld = shadingData.frame.toWorld(wiLocal);
		pdf = PDF(shadingData, wiWorld);
		reflectedColour = evaluate(shadingData, wiWorld);
		return wiWorld;
	}
	Colour evaluate(const ShadingData& shadingData, const Vec3& wi)
	{
		Vec3 woLocal = shadingData.frame.toLocal(shadingData.wo);
		Vec3 wiLocal = shadingData.frame.toLocal(wi);


		if (wiLocal.z <= 0.0f || woLocal.z <= 0.0f) return Colour(0, 0, 0);

		Vec3 h = (wiLocal + woLocal).normalize();

		Colour F = ShadingHelper::fresnelConductor(Dot(wiLocal, h), eta, k);
		float D = ShadingHelper::Dggx(h, alpha);
		float G = ShadingHelper::Gggx(wiLocal, woLocal, alpha);

		return albedo->sample(shadingData.tu, shadingData.tv) * F * (D * G / (4.0f * fabsf(wiLocal.z) * fabsf(woLocal.z)));
		//Cook-Torrance
	}

	float PDF(const ShadingData& shadingData, const Vec3& wi)
	{
		Vec3 woLocal = shadingData.frame.toLocal(shadingData.wo);
		Vec3 wiLocal = shadingData.frame.toLocal(wi);
		Vec3 h = (wiLocal + woLocal).normalize();

		float D = ShadingHelper::Dggx(h, alpha);


		return D * h.z / (4.0f * Dot(wiLocal, h));
	}
	bool isPureSpecular()
	{
		return false;
	}
	bool isTwoSided()
	{
		return true;
	}
	float mask(const ShadingData& shadingData)
	{
		return albedo->sampleAlpha(shadingData.tu, shadingData.tv);
	}
};

class GlassBSDF : public BSDF
{
public:
	Texture* albedo;
	float intIOR;
	float extIOR;
	GlassBSDF() = default;
	GlassBSDF(Texture* _albedo, float _intIOR, float _extIOR)
	{
		albedo = _albedo;
		intIOR = _intIOR;
		extIOR = _extIOR;
	}


	Vec3 sample(const ShadingData& shadingData, Sampler* sampler, Colour& reflectedColour, float& pdf)
	{
		Vec3 woLocal = shadingData.frame.toLocal(shadingData.wo);
		float F = ShadingHelper::fresnelDielectric(woLocal.z, intIOR, extIOR);

		if (sampler->next() < F) 
		{
			Vec3 wiLocal(-woLocal.x, -woLocal.y, woLocal.z);
			pdf = F;
			reflectedColour = albedo->sample(shadingData.tu, shadingData.tv) * (F / fabsf(wiLocal.z));
			return shadingData.frame.toWorld(wiLocal);
		}
		else 
		{
			float n1 = extIOR;
			float n2 = intIOR;
			Vec3 normal(0, 0, 1);

			if (woLocal.z < 0.0f) 
			{ 
				std::swap(n1, n2); normal = -normal;
			}

			float shang = n1 / n2;
			float cosThetaI = fabsf(woLocal.z);
			float sinThetaTfang = shang * shang * (1.0f - cosThetaI * cosThetaI);
			float cosThetaT = sqrtf(std::max(0.0f, 1.0f - sinThetaTfang));

			Vec3 wiLocal = -woLocal * shang + normal * (shang * cosThetaI - cosThetaT);
			pdf = 1.0f - F;
			reflectedColour = albedo->sample(shadingData.tu, shadingData.tv) * ((1.0f - F) * (n2 * n2) / (n1 * n1) / fabsf(wiLocal.z));
			return shadingData.frame.toWorld(wiLocal);
		}
	}
	Colour evaluate(const ShadingData& shadingData, const Vec3& wi)
	{
		// Replace this with Glass evaluation code
		return Colour(0.0f, 0.0f, 0.0f);
	}
	float PDF(const ShadingData& shadingData, const Vec3& wi)
	{
		// Replace this with GlassPDF
		return 0.0f;
	}
	bool isPureSpecular()
	{
		return true;
	}
	bool isTwoSided()
	{
		return false;
	}
	float mask(const ShadingData& shadingData)
	{
		return albedo->sampleAlpha(shadingData.tu, shadingData.tv);
	}
};

class DielectricBSDF : public BSDF
{
public:
	Texture* albedo;
	float intIOR;
	float extIOR;
	float alpha;
	DielectricBSDF() = default;
	DielectricBSDF(Texture* _albedo, float _intIOR, float _extIOR, float roughness)
	{
		albedo = _albedo;
		intIOR = _intIOR;
		extIOR = _extIOR;
		alpha = 1.62142f * sqrtf(roughness);
	}
	Vec3 sample(const ShadingData& shadingData, Sampler* sampler, Colour& reflectedColour, float& pdf)
	{
		// Replace this with Dielectric sampling code
		Vec3 wi = SamplingDistributions::cosineSampleHemisphere(sampler->next(), sampler->next());
		pdf = wi.z / M_PI;
		reflectedColour = albedo->sample(shadingData.tu, shadingData.tv) / M_PI;
		wi = shadingData.frame.toWorld(wi);
		return wi;
	}
	Colour evaluate(const ShadingData& shadingData, const Vec3& wi)
	{
		// Replace this with Dielectric evaluation code
		return albedo->sample(shadingData.tu, shadingData.tv) / M_PI;
	}
	float PDF(const ShadingData& shadingData, const Vec3& wi)
	{
		// Replace this with Dielectric PDF
		Vec3 wiLocal = shadingData.frame.toLocal(wi);
		return SamplingDistributions::cosineHemispherePDF(wiLocal);
	}
	bool isPureSpecular()
	{
		return false;
	}
	bool isTwoSided()
	{
		return false;
	}
	float mask(const ShadingData& shadingData)
	{
		return albedo->sampleAlpha(shadingData.tu, shadingData.tv);
	}
};

class OrenNayarBSDF : public BSDF
{
public:
	Texture* albedo;
	float sigma;
	OrenNayarBSDF() = default;
	OrenNayarBSDF(Texture* _albedo, float _sigma)
	{
		albedo = _albedo;
		sigma = _sigma;
	}
	Vec3 sample(const ShadingData& shadingData, Sampler* sampler, Colour& reflectedColour, float& pdf)
	{
		// Replace this with OrenNayar sampling code
		Vec3 wi = SamplingDistributions::cosineSampleHemisphere(sampler->next(), sampler->next());
		pdf = wi.z / M_PI;
		reflectedColour = albedo->sample(shadingData.tu, shadingData.tv) / M_PI;
		wi = shadingData.frame.toWorld(wi);
		return wi;
	}
	Colour evaluate(const ShadingData& shadingData, const Vec3& wi)
	{
		// Replace this with OrenNayar evaluation code
		return albedo->sample(shadingData.tu, shadingData.tv) / M_PI;
	}
	float PDF(const ShadingData& shadingData, const Vec3& wi)
	{
		// Replace this with OrenNayar PDF
		Vec3 wiLocal = shadingData.frame.toLocal(wi);
		return SamplingDistributions::cosineHemispherePDF(wiLocal);
	}
	bool isPureSpecular()
	{
		return false;
	}
	bool isTwoSided()
	{
		return true;
	}
	float mask(const ShadingData& shadingData)
	{
		return albedo->sampleAlpha(shadingData.tu, shadingData.tv);
	}
};

class PlasticBSDF : public BSDF
{
public:
	Texture* albedo;
	float intIOR;
	float extIOR;
	float alpha;
	PlasticBSDF() = default;
	PlasticBSDF(Texture* _albedo, float _intIOR, float _extIOR, float roughness)
	{
		albedo = _albedo;
		intIOR = _intIOR;
		extIOR = _extIOR;
		alpha = 1.62142f * sqrtf(roughness);
	}
	float alphaToPhongExponent()
	{
		return (2.0f / SQ(std::max(alpha, 0.001f))) - 2.0f;
	}
	Vec3 sample(const ShadingData& shadingData, Sampler* sampler, Colour& reflectedColour, float& pdf)
	{
		// Replace this with Plastic sampling code
		Vec3 wi = SamplingDistributions::cosineSampleHemisphere(sampler->next(), sampler->next());
		pdf = wi.z / M_PI;
		reflectedColour = albedo->sample(shadingData.tu, shadingData.tv) / M_PI;
		wi = shadingData.frame.toWorld(wi);
		return wi;
	}
	Colour evaluate(const ShadingData& shadingData, const Vec3& wi)
	{
		// Replace this with Plastic evaluation code
		return albedo->sample(shadingData.tu, shadingData.tv) / M_PI;
	}
	float PDF(const ShadingData& shadingData, const Vec3& wi)
	{
		// Replace this with Plastic PDF
		Vec3 wiLocal = shadingData.frame.toLocal(wi);
		return SamplingDistributions::cosineHemispherePDF(wiLocal);
	}
	bool isPureSpecular()
	{
		return false;
	}
	bool isTwoSided()
	{
		return true;
	}
	float mask(const ShadingData& shadingData)
	{
		return albedo->sampleAlpha(shadingData.tu, shadingData.tv);
	}
};

class LayeredBSDF : public BSDF
{
public:
	BSDF* base;
	Colour sigmaa;
	float thickness;
	float intIOR;
	float extIOR;
	LayeredBSDF() = default;
	LayeredBSDF(BSDF* _base, Colour _sigmaa, float _thickness, float _intIOR, float _extIOR)
	{
		base = _base;
		sigmaa = _sigmaa;
		thickness = _thickness;
		intIOR = _intIOR;
		extIOR = _extIOR;
	}
	Vec3 sample(const ShadingData& shadingData, Sampler* sampler, Colour& reflectedColour, float& pdf)
	{
		// Add code to include layered sampling
		return base->sample(shadingData, sampler, reflectedColour, pdf);
	}
	Colour evaluate(const ShadingData& shadingData, const Vec3& wi)
	{
		// Add code for evaluation of layer
		return base->evaluate(shadingData, wi);
	}
	float PDF(const ShadingData& shadingData, const Vec3& wi)
	{
		// Add code to include PDF for sampling layered BSDF
		return base->PDF(shadingData, wi);
	}
	bool isPureSpecular()
	{
		return base->isPureSpecular();
	}
	bool isTwoSided()
	{
		return true;
	}
	float mask(const ShadingData& shadingData)
	{
		return base->mask(shadingData);
	}
};