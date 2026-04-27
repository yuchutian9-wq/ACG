#pragma once

#include "Core.h"
#include "Sampling.h"
#include "Geometry.h"
#include "Imaging.h"
#include "Materials.h"
#include "Lights.h"
#include "Scene.h"
#include <queue>
#include "GamesEngineeringBase.h"
#include <thread>
#include <functional>
#include <OpenImageDenoise/oidn.hpp>


struct Photon
{
	Vec3 pos;
	Colour power;
	Vec3 wi;
	int axis;
};
struct KDNode
{
	Photon photon;
	KDNode* left = nullptr;
	KDNode* right = nullptr;
	int axis = 0;
};

struct PhotonResult
{
	Photon photon;
	float distSq;
	bool operator<(const PhotonResult& other) const
	{
		return distSq < other.distSq;
	}
};

bool comparePhotonX(const Photon& a, const Photon& b) 
{
	return a.pos.x < b.pos.x;
}

bool comparePhotonY(const Photon& a, const Photon& b) 
{
	return a.pos.y < b.pos.y;
}

bool comparePhotonZ(const Photon& a, const Photon& b) 
{
	return a.pos.z < b.pos.z;
}

class PhotonKDTree
{
public:
	KDNode* root = nullptr;

	KDNode* build(std::vector<Photon>& photons, int start, int end, int depth)
	{
		if (start >= end) return nullptr;

		int axis = depth % 3;

		int mid = (start + end) / 2;

		if (axis == 0) 
		{
			std::sort(photons.begin() + start, photons.begin() + end, comparePhotonX);
		}
		else if (axis == 1) 
		{
			std::sort(photons.begin() + start, photons.begin() + end, comparePhotonY);
		}
		else if (axis == 2)
		{
			std::sort(photons.begin() + start, photons.begin() + end, comparePhotonZ);
		}

		KDNode* node = new KDNode();
		node->photon = photons[mid];
		node->axis = axis;
		node->left = build(photons, start, mid, depth + 1);
		node->right = build(photons, mid + 1, end, depth + 1);

		return node;
	}

	void init(std::vector<Photon>& photons)
	{
		root = build(photons, 0, (int)photons.size(), 0);
	}
	void locatePhotons(KDNode* node, const Vec3& p, int k, float& maxDistSq, std::priority_queue<PhotonResult>& pq)
	{
		if (node == nullptr) return;

		//dis
		float dx = node->photon.pos.x - p.x;
		float dy = node->photon.pos.y - p.y;
		float dz = node->photon.pos.z - p.z;
		float distSq = dx * dx + dy * dy + dz * dz;

		if (distSq < maxDistSq)
		{
			PhotonResult res;
			res.photon = node->photon;
			res.distSq = distSq;
			pq.push(res);

			if (pq.size() > k)
			{
				pq.pop();
			}
			if (pq.size() == k)
			{
				maxDistSq = pq.top().distSq;
			}

			////
		}

		float axisDist = 0.0f;
		{
			if (node->axis == 0)
			{
				axisDist = p.x - node->photon.pos.x;
			}

			else if (node->axis == 1)
			{
				axisDist = p.y - node->photon.pos.y;
			}

			else
			{
				axisDist = p.z - node->photon.pos.z;
			}

			if (axisDist < 0.0f)
			{
				locatePhotons(node->left, p, k, maxDistSq, pq);
				if (axisDist * axisDist < maxDistSq)
				{
					locatePhotons(node->right, p, k, maxDistSq, pq);
				}
			}


			else
			{
				locatePhotons(node->right, p, k, maxDistSq, pq);
				if (axisDist * axisDist < maxDistSq)
				{
					locatePhotons(node->left, p, k, maxDistSq, pq);
				}
			}
		}
	}
};

class RayTracer
{
public:
	Scene* scene;
	GamesEngineeringBase::Window* canvas;
	Film* film;

	Film* albedoFilm; //Aov
	Film* normalFilm; 


	std::vector<Photon> photonMap; //photonMap 
	PhotonKDTree photonTree; //KDTree

	MTRandom *samplers;
	std::thread **threads;
	int numProcs;
	void init(Scene* _scene, GamesEngineeringBase::Window* _canvas)
	{
		scene = _scene;
		canvas = _canvas;


		film = new Film();
		film->init((unsigned int)scene->camera.width, (unsigned int)scene->camera.height, new BoxFilter());

		albedoFilm = new Film();
		albedoFilm->init((unsigned int)scene->camera.width, (unsigned int)scene->camera.height, new BoxFilter());

		normalFilm = new Film();
		normalFilm->init((unsigned int)scene->camera.width, (unsigned int)scene->camera.height, new BoxFilter());



		SYSTEM_INFO sysInfo;
		GetSystemInfo(&sysInfo);
		numProcs = sysInfo.dwNumberOfProcessors;
		threads = new std::thread*[numProcs];
		samplers = new MTRandom[numProcs];
		clear();
	}
	void clear()
	{
		film->clear();
		albedoFilm->clear();
		normalFilm->clear();
	}
	float directionalLightPDF(const ShadingData& shadingData, const Vec3& wi, const IntersectionData* hit = nullptr) const
	{
		if (scene->lights.empty())
		{
			return 0.0f;
		}

		float lightPickPMF = scene->sceneLightSelectionPMF();

		if (hit == nullptr || hit->t == FLT_MAX)
		{
			if (scene->background == nullptr)
			{
				return 0.0f;
			}
			return lightPickPMF * scene->background->PDF(shadingData, wi);
		}

		Triangle& tri = scene->triangles[hit->ID];
		if (!scene->materials[tri.materialIndex]->isLight())
		{
			return 0.0f;
		}

		float cosLight = fabsf(Dot(tri.gNormal(), -wi));
		if (cosLight <= 1e-6f)
		{
			return 0.0f;
		}

		float dist2 = hit->t * hit->t;
		float pdfA;
		if (tri.area > 0.0f)
		{
			pdfA = 1.0f / tri.area;
		}
		else
		{
			pdfA = 0.0f;
		}

		return lightPickPMF * (pdfA * dist2 / cosLight);
	}

	Colour sampleDirectLightMIS(const ShadingData& shadingData, Sampler* sampler)
	{
		Colour Ld(0.0f, 0.0f, 0.0f);
		if (shadingData.bsdf->isPureSpecular() || scene->lights.empty())
		{
			return Ld;
		}

		float lightPMF = 0.0f;
		Light* light = scene->sampleLight(sampler, lightPMF);
		if (light == nullptr || lightPMF <= 0.0f)
		{
			return Ld;
		}

		Colour Le;
		float lightCondPdf = 0.0f;

		Vec3 xLight = light->sample(shadingData, sampler, Le, lightCondPdf);
		Vec3 d = xLight - shadingData.x;
		float dist2 = d.lengthSq();
		if (dist2 <= EPSILON)
		{
			return Ld;
		}

		float dist = sqrtf(dist2);
		Vec3 wi = d / dist;

		float cosSurface = Dot(shadingData.sNormal, wi);
		float cosLight = fabsf(Dot(light->normal(shadingData, wi), -wi));

		if (cosSurface > 0.0f && cosLight > 0.0f && scene->visible(shadingData.x, xLight))
		{
			float lightPdfW = lightCondPdf * dist2 / cosLight;
			float fullLightPdf = lightPMF * lightPdfW;
			float bsdfPdf = shadingData.bsdf->PDF(shadingData, wi);

			float w = SamplingDistributions::powerHeuristic(fullLightPdf, bsdfPdf);
			Colour f = shadingData.bsdf->evaluate(shadingData, wi);

			float maxPdf;
			if (fullLightPdf > 1e-6f)
			{
				maxPdf = fullLightPdf;
			}
			else
			{
				maxPdf = 1e-6f;
			}

			Ld = (f * Le) * (cosSurface * w / maxPdf);
		}
		return Ld;
	}

	Colour pathTrace(Ray& r, Colour pathThroughput, int depth, Sampler* sampler, float prevBSDFPdf = 0.0f, bool prevWasSpecular = true, const ShadingData* prevShading = nullptr)
	{
		IntersectionData hit = scene->traverse(r);

		if (hit.t == FLT_MAX)
		{
			if (scene->background == nullptr)
			{
				return Colour(0.0f, 0.0f, 0.0f);
			}
			Colour Le = scene->background->evaluate(r.dir);
			if (prevWasSpecular || prevShading == nullptr)
			{
				return pathThroughput * Le;
			}
			float lightPdf = scene->sceneLightSelectionPMF() * scene->background->PDF(*prevShading, r.dir);
			float w = SamplingDistributions::powerHeuristic(prevBSDFPdf, lightPdf);
			return pathThroughput * (Le * w);
		}

		ShadingData sData = scene->calculateShadingData(hit, r);
		if (sData.bsdf == nullptr)
		{
			return Colour(0.0f, 0.0f, 0.0f);
		}

		if (sData.bsdf->isLight())
		{
			Colour Le = sData.bsdf->emit(sData, sData.wo);
			if (prevWasSpecular || prevShading == nullptr)
			{
				return pathThroughput * Le;
			}
			float lightPdf = directionalLightPDF(*prevShading, r.dir, &hit);
			float w = SamplingDistributions::powerHeuristic(prevBSDFPdf, lightPdf);
			return pathThroughput * (Le * w);
		}

		Colour L = pathThroughput * sampleDirectLightMIS(sData, sampler);

		float pCont = std::min(0.95f, pathThroughput.Lum());
		if (depth > 3)
		{
			if (sampler->next() > pCont)
			{
				return L;
			}
			pathThroughput = pathThroughput / pCont;
		}

		float bsdfPdf = 0.0f;
		Colour f;
		Vec3 wi = sData.bsdf->sample(sData, sampler, f, bsdfPdf);

		if (bsdfPdf <= 1e-6f || f.Lum() <= 0.0f)
		{
			return L;
		}

		if (sData.bsdf->isPureSpecular())
		{
			float cosTheta = std::max(0.0f, Dot(sData.sNormal, wi));
			Colour nextThroughput = pathThroughput * (f * cosTheta / bsdfPdf);
			Ray nextRay(sData.x + wi * EPSILON, wi);
			return L + pathTrace(nextRay, nextThroughput, depth + 1, sampler, bsdfPdf, true, &sData);
		}
		Colour pm = pDensity(sData, 600, 0.7f);
		return L + pathThroughput * pm * 0.4f;
	}
	Colour direct(Ray& r, Sampler* sampler)
	{
		// Compute direct lighting for an image sampler here
		return Colour(0.0f, 0.0f, 0.0f);
	}
	Colour albedo(Ray& r)
	{
		IntersectionData intersection = scene->traverse(r);
		if (intersection.t < FLT_MAX)
		{
			ShadingData shadingData = scene->calculateShadingData(intersection, r);
			if (shadingData.bsdf->isLight())
			{
				return shadingData.bsdf->emit(shadingData, shadingData.wo);
			}
			return shadingData.bsdf->evaluate(shadingData, Vec3(0, 1, 0)) * M_PI;
		}

		if (scene->background != nullptr)
		{
			return scene->background->evaluate(r.dir);
		}

		return Colour(0.0f, 0.0f, 0.0f);
	}
	Colour viewNormals(Ray& r)
	{
		IntersectionData intersection = scene->traverse(r);
		if (intersection.t < FLT_MAX)
		{
			ShadingData shadingData = scene->calculateShadingData(intersection, r);
			float nx = fabsf(shadingData.sNormal.x);
			float ny = fabsf(shadingData.sNormal.y);
			float nz = fabsf(shadingData.sNormal.z);
			return Colour(nx, ny, nz);
		}
		return Colour(0.0f, 0.0f, 0.0f);
	}
	void render()
	{
		film->incrementSPP();
		albedoFilm->incrementSPP();
		normalFilm->incrementSPP();
		unsigned int threadCount = std::thread::hardware_concurrency();
		if (threadCount == 0) threadCount = 4;
		if (threadCount > 11) threadCount = 11;
		if (threadCount > film->height) threadCount = film->height;

		const unsigned int tileSize = 16;
		const unsigned int tilesX = (film->width + tileSize - 1) / tileSize;
		const unsigned int tilesY = (film->height + tileSize - 1) / tileSize;
		const unsigned int totalTiles = tilesX * tilesY;

		std::atomic<unsigned int> nextTile(0);
		std::vector<std::thread> workers;
		workers.reserve(threadCount);

		auto worker = [this, &nextTile, tileSize, tilesX, totalTiles](unsigned int threadId)
			{
				while (true)
				{
					unsigned int tileIndex = nextTile.fetch_add(1);
					if (tileIndex >= totalTiles)
					{
						break;
					}

					unsigned int tileY = tileIndex / tilesX;
					unsigned int tileX = tileIndex % tilesX;
					unsigned int xStart = tileX * tileSize;
					unsigned int yStart = tileY * tileSize;
					unsigned int xEnd = std::min(xStart + tileSize, film->width);
					unsigned int yEnd = std::min(yStart + tileSize, film->height);

					for (unsigned int y = yStart; y < yEnd; ++y)
					{
						for (unsigned int x = xStart; x < xEnd; ++x)
						{
							float px = (float)x + samplers[threadId].next();
							float py = (float)y + samplers[threadId].next();

							Ray ray = scene->camera.generateRay(px, py);
							Colour col = pathTrace(ray, Colour(1.0f, 1.0f, 1.0f), 0, &samplers[threadId]);

							film->splat(px, py, col);
							Colour alb = albedo(ray);
							albedoFilm->splat(px, py, alb);

							Colour norm = viewNormals(ray);
							normalFilm->splat(px, py, norm);


							unsigned char r = 0; 
							unsigned char g = 0;
							unsigned char b = 0;

							film->tonemap(x, y, r, g, b, 1.0f);
							canvas->draw(x, y, r, g, b);
						}
					}
				}
			};

		for (unsigned int t = 0; t < threadCount; ++t)
		{
			workers.emplace_back(worker, t);
		}

		for (auto& th : workers)
		{
			th.join();
		}
	}
	int getSPP()
	{
		return film->SPP;
	}
	void saveHDR(std::string filename)
	{
		film->save(filename);
		albedoFilm->save("albedo.hdr");
		normalFilm->save("normal.hdr");
	}
	void savePNG(std::string filename)
	{
		stbi_write_png(filename.c_str(), canvas->getWidth(), canvas->getHeight(), 3, canvas->getBackBuffer(), canvas->getWidth() * 3);
	}
	void denoise()
	{
		int width = (int)film->width;
		int height = (int)film->height;
		int numPixels = width * height;

		std::vector<float> colorBuffer(numPixels * 3);
		std::vector<float> albedoBuffer(numPixels * 3);
		std::vector<float> normalBuffer(numPixels * 3);
		std::vector<float> outputBuffer(numPixels * 3);

		for (int i = 0; i < numPixels; i++)
		{
			Colour c = film->film[i];
			if (film->SPP > 0)
			{
				c = c / (float)film->SPP;
			}
			colorBuffer[i * 3 + 0] = c.r;
			colorBuffer[i * 3 + 1] = c.g;
			colorBuffer[i * 3 + 2] = c.b;

			Colour a = albedoFilm->film[i];
			if (albedoFilm->SPP > 0)
			{
				a = a / (float)albedoFilm->SPP;
			}
			albedoBuffer[i * 3 + 0] = a.r;
			albedoBuffer[i * 3 + 1] = a.g;
			albedoBuffer[i * 3 + 2] = a.b;

			Colour n = normalFilm->film[i];
			if (normalFilm->SPP > 0)
			{
				n = n / (float)normalFilm->SPP;
			}
			normalBuffer[i * 3 + 0] = n.r;
			normalBuffer[i * 3 + 1] = n.g;
			normalBuffer[i * 3 + 2] = n.b;
		}

		oidn::DeviceRef device = oidn::newDevice(oidn::DeviceType::CPU);
		device.commit();



		oidn::FilterRef filter = device.newFilter("RT");
		filter.setImage("color", colorBuffer.data(), oidn::Format::Float3, width, height);
		filter.setImage("albedo", albedoBuffer.data(), oidn::Format::Float3, width, height);
		filter.setImage("normal", normalBuffer.data(), oidn::Format::Float3, width, height);
		filter.setImage("output", outputBuffer.data(), oidn::Format::Float3, width, height);
		filter.set("hdr", true);
		filter.commit();
		filter.execute();

		///////////////////////////////////////////////////////
		// /////


		//////////////////////////////////////////


		Film* denoisedFilm = new Film();
		denoisedFilm->init(width, height, new BoxFilter());
		denoisedFilm->SPP = 1;

		for (int i = 0; i < numPixels; i++)
		{
			denoisedFilm->film[i] = Colour(outputBuffer[i * 3 + 0], outputBuffer[i * 3 + 1], outputBuffer[i * 3 + 2]);
		}

		denoisedFilm->save("Final.hdr");
		delete denoisedFilm;
	}
	void shootPhotons(int numToEmit)
	{
		photonMap.clear();
		if (scene->lights.empty()) return;

		Sampler* sampler = &samplers[0];

		for (int i = 0; i < numToEmit; ++i)
		{
			float lightPdf = 0.0f;
			float posPdf = 0.0f;
			float dirPdf = 0.0f;


			Light* light = scene->sampleLight(sampler, lightPdf);
			if (light == nullptr || lightPdf <= 0.0f) continue;



			Vec3 pos = light->samplePositionFromLight(sampler, posPdf);
			Vec3 dir = light->sampleDirectionFromLight(sampler, dirPdf);




			if (posPdf <= 0.0f || dirPdf <= 0.0f) continue;



			Colour Le = light->evaluate(dir);

			Colour photonPower = Le / (lightPdf * posPdf * dirPdf * (float)numToEmit);

			Ray photonRay(pos + dir * EPSILON, dir);
			tracePhoton(photonRay, photonPower, 0, sampler);
		}

		photonTree.init(photonMap);
	}

	void tracePhoton(Ray& r, Colour power, int depth, Sampler* sampler)
	{
		if (depth > 10) return;

		IntersectionData hit = scene->traverse(r);

		if (hit.t == FLT_MAX) return;



		ShadingData sData = scene->calculateShadingData(hit, r);


		if (sData.bsdf == nullptr) return;

		if (!sData.bsdf->isPureSpecular()) //ispure
		{
			Photon p;
			p.pos = sData.x;
			p.power = power;
			p.wi = -r.dir;
			photonMap.push_back(p);
		}

		float bsdfPdf = 0.0f;
		Colour f;
		Vec3 wi = sData.bsdf->sample(sData, sampler, f, bsdfPdf);

		if (bsdfPdf <= 0.00001f) return;

		float percent = std::min(0.95f, f.Lum());

		if (sampler->next() > percent) return;

		//update
		Colour nextPower = power * f * (fabsf(Dot(sData.sNormal, wi)) / (bsdfPdf * percent));
		Ray nextRay(sData.x + wi * EPSILON, wi);
		tracePhoton(nextRay, nextPower, depth + 1, sampler);
	}
	Colour pDensity(const ShadingData& sData, int k, float initialRadius)
	{

		std::priority_queue<PhotonResult> pq;
		float maxDistSq = initialRadius * initialRadius;

		photonTree.locatePhotons(photonTree.root, sData.x, k, maxDistSq, pq);

		if (pq.empty()) return Colour(0, 0, 0);

		Colour combinedPower(0, 0, 0);
		int foundCount = (int)pq.size();

		while (!pq.empty())
		{
			PhotonResult res = pq.top();
			pq.pop();

			//L = sum(fr * Power) / Area
			Colour fr = sData.bsdf->evaluate(sData, res.photon.wi);
			combinedPower = combinedPower + (fr * res.photon.power);
		}

		float area = PI * maxDistSq;
		return combinedPower / area;
	}
};