#include <nori/integrator.h>
#include <nori/scene.h>
#include <nori/emitter.h>
#include <nori/warp.h>
#include <nori/bsdf.h>
#include <nori/participatingMedia.h>
#include <limits>

NORI_NAMESPACE_BEGIN

class SingleScattering : public Integrator {
private:
    // Ray marching parameters
    float m_stepSize;    // Fixed step size for marching
    int m_maxSteps;      // Maximum number of steps (safety limit)
    float m_maxDistance; // Maximum distance to march (when no medium)

    // Para clampear valores negativos
    Color3f clampPositive(const Color3f& c) const {
        return Color3f(std::max(0.f, c.r()), std::max(0.f, c.g()), std::max(0.f, c.b()));
    }

public:
    SingleScattering(const PropertyList& props) {
        m_stepSize = props.getFloat("stepSize", 1.0f);
        m_maxSteps = props.getInteger("maxSteps", 256);
        m_maxDistance = props.getFloat("maxDistance", 100.0f);
    }

    Color3f Li(const Scene* scene, Sampler* sampler, const Ray3f& ray) const override {
        Color3f L(0.0f);
        Color3f L_surface(0.0f);

        // Obtener el medio de la escena
        const std::vector<Medium*>& media = scene->getMedia();
        const Medium* medium = media.empty() ? nullptr : media[0];

        // 1. Surface intersection
        Intersection its;
        float tMax = m_maxDistance;
        bool hitSurface = false;

        if (scene->rayIntersect(ray, its)) {
            tMax = its.t;
            hitSurface = true;

            // Surface direct contribution (si es emisor)
            if (its.mesh->isEmitter()) {
                const Emitter* emitter = its.mesh->getEmitter();
                EmitterQueryRecord lRec(
                    emitter,
                    ray.o,
                    its.p,
                    its.shFrame.n,
                    its.uv
                );
                L_surface = emitter->eval(lRec);
            }

            // NEE para superficies con BSDF (direct lighting)
            if (its.mesh->getBSDF()) {
                const std::vector<Emitter*>& sceneLights = scene->getLights();
                if (!sceneLights.empty()) {
                    // Muestrear una luz al azar
                    size_t idx = std::min(
                        (size_t)(sampler->next1D() * sceneLights.size()),
                        sceneLights.size() - 1
                    );
                    const Emitter* light = sceneLights[idx];

                    EmitterQueryRecord eRec(its.p);
                    Color3f Le = light->sample(eRec, sampler->next2D(), 0.f);

                    // NEE shadow ray
                    if (!Le.isZero() && eRec.pdf > 0.f) {
                        float shadowMaxT = std::isfinite(eRec.dist)
                            ? (eRec.dist - Epsilon)
                            : std::numeric_limits<float>::infinity();
                        Ray3f shadowRay(its.p, eRec.wi, Epsilon, shadowMaxT);

                        // si no intersecta nada, luz visible
                        if (!scene->rayIntersect(shadowRay)) {
                            // Evaluate BSDF in light direction: out -> -ray.d (to camera); in -> eRec.wi (from light)
                            BSDFQueryRecord bRec(its.toLocal(-ray.d), its.toLocal(eRec.wi), its.uv, ESolidAngle);
                            Color3f bsdfVal = its.mesh->getBSDF()->eval(bRec);
                            float cosTheta = std::max(0.f, its.shFrame.n.dot(eRec.wi));
                            float pdfLight = eRec.pdf / (float)sceneLights.size();
                            L_surface += Le * bsdfVal * cosTheta / pdfLight;
                        }
                    }
                }
            }
        } else {
            L_surface = scene->getBackground(ray);
        }

        // Si no hay medio, return solo la contribucion de superficie
        if (!medium) {
            return clampPositive(L_surface);
        }

        // 2. Interseccion con el bounding box del medio
        float tEntry, tExit;
        if (!medium->rayIntersect(ray, tEntry, tExit)) {
            // El rayo no atraviesa el medio
            return clampPositive(L_surface);
        }

        // Limitar al rango valido
        tEntry = std::max(tEntry, Epsilon);
        tExit = std::min(tExit, tMax);

        if (tEntry >= tExit) {
            return clampPositive(L_surface);
        }

        // 3. Calcular transmitancia hasta la primera superficie usando el medio
        // empieza en tEntry, direccion ray.d, con rango válido [0, tExit - tEntry]
        Ray3f rayToSurface(ray(tEntry), ray.d, 0.f, tExit - tEntry);

        MediumQueryRecord mRec;
        mRec.tmax = tExit - tEntry;

        Color3f transmittanceToSurface = medium->transmittance(rayToSurface, sampler, mRec);
        // Aplicar transmitancia a la luz de superficie
        // L_surface ya contiene la iluminación directa de la superficie calculada como si no hubiera medio,
        // asi que ahora la atenúo por el medio que hay entre l cámara y la superficie.
        L += L_surface * transmittanceToSurface;

        const std::vector<Emitter*>& lights = scene->getLights();
        if (lights.empty()) {
            return clampPositive(L);
        }

        // Hasta aquí tengo: L_surface y transmitancia cámara-superficie.

        // 4. Ray Marching para single scattering
        float marchDistance = tExit - tEntry;
        int numSteps = std::min(m_maxSteps, (int)std::ceil(marchDistance / m_stepSize));

        for (int i = 0; i < numSteps; ++i) {
            // Muestreo aleatorio uniforme dentro de cada subintervalo (con jittering)
            float t = tEntry + (i + sampler->next1D()) * m_stepSize;
            if (t >= tExit) break;

            Point3f scatterPos = ray(t); // punto de scattering

            // Verificar que estamos dentro del medio
            if (medium->medium_density(scatterPos) <= 0.0f) continue;

            // Transmitancia desde t_entry hasta punto de scattering
            Ray3f rayIn(ray(tEntry), ray.d, 0.f, t - tEntry);

            // integrar rayo desde t_entry hasta t-t_entry
            MediumQueryRecord mRecCam;
            mRecCam.tmax = t - tEntry;

            Color3f transmittance = medium->transmittance(rayIn, sampler, mRecCam);

            // Muestrear una luz al azar
            size_t lightIdx = std::min(
                (size_t)(sampler->next1D() * lights.size()),
                lights.size() - 1
            );
            const Emitter* emitter = lights[lightIdx];

            // Sample the emitter
            EmitterQueryRecord eRec(scatterPos);
            Color3f Le = emitter->sample(eRec, sampler->next2D(), 0.f);

            if (!Le.isZero() && eRec.pdf > 0.f) {
                float shadowMaxT = std::isfinite(eRec.dist)
                    ? (eRec.dist - Epsilon)
                    : std::numeric_limits<float>::infinity();

                Ray3f shadowRay(scatterPos, eRec.wi, Epsilon, shadowMaxT);

                if (!scene->rayIntersect(shadowRay)) {
                    // Transmitancia punto de scattering -> luz
                    MediumQueryRecord mRecLight;
                    mRecLight.tmax = eRec.dist;
                    Color3f transmittanceToLight = medium->transmittance(shadowRay, sampler, mRecLight);

                    // Funcion de fase usando el medio
                    // desde la luz hacia la camara
                    float phase = medium->eval_phase_f(-ray.d, eRec.wi);

                    // PDF de seleccion de luz
                    float pdfLight = eRec.pdf / (float)lights.size();

                    // sigma_s(p) = albedo * sigma_t(p) = albedo * medium_density(p) * sigma_t_max
                    float sigma_s = medium->getSigma_s(scatterPos);

                    // Acumular: T_cam->x * sigma_s(p) * phase * T_x->light * Le * stepSize / pdf
                    Color3f contribution = transmittance * sigma_s * phase * transmittanceToLight * Le * m_stepSize / pdfLight;
                    // Clampear contribución para evitar valores negativos por errores numéricos
                    L += clampPositive(contribution);
                }
            }
        }

        return clampPositive(L);
    }

    std::string toString() const override {
        return tfm::format(
            "SingleScattering[\n"
            "  stepSize = %f,\n"
            "  maxSteps = %d,\n"
            "  maxDistance = %f\n"
            "]",
            m_stepSize, m_maxSteps, m_maxDistance
        );
    }
};

NORI_REGISTER_CLASS(SingleScattering, "single_scattering");
NORI_NAMESPACE_END
