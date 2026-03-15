#pragma once

#include <nori/object.h>
#include <nori/bbox.h>
#include <nori/sampler.h>

NORI_NAMESPACE_BEGIN

/**
 * \brief Medium query record for volumetric interactions
 */
struct MediumQueryRecord {
    /// Sampled position
    Point3f p;
    /// Unoccluded distance along the ray
    float tmax;
    /// if the medium has been sampled, it will be set to true
    bool isValid;
};

/**
 * \brief Participating medium class
 *
 * Supports homogeneous and heterogeneous media with optional Perlin noise.
 * Parameters:
 *   - sigma_t_max: maximum extinction coefficient (majorant for delta tracking)
 *   - albedo: single scattering albedo (sigma_s / sigma_t)
 *   - perlin_weight: weight for Perlin noise modulation [0,1]
 *   - perlin_scale: frequency/scale of Perlin noise
 *   - perlin_octaves: number of octaves for fractal Perlin noise
 *   - edge_falloff: thickness of edge falloff [0,1], 0 = hard edges
 *   - density_function_type: 1=homogeneous, 2-5=heterogeneous
 *   - phase_function_type: 1=Isotropic, 2=Henyey-Greenstein
 *   - g: asymmetry parameter for Henyey-Greenstein phase function
 */
class Medium : public NoriObject {
public:
    Medium(const PropertyList& propList);
    ~Medium();

    /// Density field based on spatial position, returns [0,1]
    float density_field(const Point3f& p) const;

    /// Combined density (density_field * perlin factor), returns [0,1]
    float medium_density(const Point3f& p) const;

    /// Extinction coefficient at point p: sigma_t(p) = medium_density(p) * sigma_t_max
    float getSigma_t(const Point3f& p) const;

    /// Scattering coefficient at point p: sigma_s(p) = albedo * sigma_t(p)
    float getSigma_s(const Point3f& p) const;

    /// Perlin noise at point p, returns [0,1]
    float perlin_noise(const Point3f& p) const;

    /// Transmittance along ray using ratio tracking
    Color3f transmittance(const Ray3f& ray, Sampler* sampler, MediumQueryRecord& mRec) const;

    /// Sample interaction point using delta tracking
    bool sample(const Ray3f& ray, Sampler* sampler, MediumQueryRecord& mRec) const;

    /// Evaluate phase function
    float eval_phase_f(const Vector3f& wo, const Vector3f& wi) const;

    /// Ray-bounding box intersection
    bool rayIntersect(const Ray3f& ray, float& tEntry, float& tExit) const;

    std::string toString() const override;
    EClassType getClassType() const { return EMedium; }

private:
    // Perlin noise helper functions
    float fade(float t) const;                              // Curva de interpolación suave
    float lerp(float t, float a, float b) const;            // Interpolación lineal
    float grad(int hash, float x, float y, float z) const;  // Gradiente pseudo-aleatorio
    float perlin_raw(float x, float y, float z) const;      // Ruido Perlin crudo [-1,1]
    float smoothstep(float edge0, float edge1, float x) const;  // Curva suave para falloff

protected:
    float sigma_t_max;      // Maximum extinction (majorant)
    float m_albedo;         // Single scattering albedo
    float perlin_weight;    // Perlin noise weight [0,1]
    float perlin_scale;     // Frequency/scale of noise
    int perlin_octaves;     // Number of octaves for fractal noise
    float edge_falloff;     // Edge falloff thickness [0,1], 0=no falloff (hard edges)
    int density_function_type;
    int phase_function_type;
    float m_g;              // Henyey-Greenstein asymmetry parameter
    BoundingBox3f bounds;
};

NORI_NAMESPACE_END