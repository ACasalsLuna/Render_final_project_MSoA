
#include <nori/warp.h>
#include <Eigen/Geometry>
#include <nori/participatingMedia.h>

NORI_NAMESPACE_BEGIN


Medium::Medium(const PropertyList &propList) {
        // Maximum extinction coefficient (majorant for delta tracking)
        sigma_t_max = propList.getFloat("sigma_t_max", 0.2f);

        // Single scattering albedo: sigma_s / sigma_t
        m_albedo = propList.getFloat("albedo", 0.1f);

        // Perlin noise parameters
        perlin_weight = propList.getFloat("perlin_weight", 0.0f);   // [0,1] cuánto afecta el ruido
        perlin_scale = propList.getFloat("perlin_scale", 4.0f);     // Frecuencia del ruido
        perlin_octaves = propList.getInteger("perlin_octaves", 4);  // Capas de detalle fractal

        // Edge falloff: 0 = bordes duros (cubo), >0 = bordes suaves (nube)
        edge_falloff = propList.getFloat("edge_falloff", 0.0f);     // [0,1]

        // Density function type (1=homogeneous, 2-5=heterogeneous)
        density_function_type = propList.getInteger("density_function_type", 1);

        // Phase function type: 1=Isotropic, 2=Henyey-Greenstein
        phase_function_type = propList.getInteger("phase_function_type", 1);

        // Henyey-Greenstein asymmetry parameter
        m_g = propList.getFloat("g", 0.0f);

        //---------- Create volume ----------------
        // Defined by : init_p.x & dims.x
        //              init_p.y & dims.y
        //              init_p.z & dims.z
        Vector3f init_p = propList.getVector("initial_point", Vector3f(0.0f));
        Vector3f dim = propList.getVector("dimensions", Vector3f(0.4f));

        bounds = BoundingBox3f(init_p - dim, init_p + dim);
        // DEBUG: show bounds
        // std::cout << "=== Medium Bounding Box ===" << std::endl;
        // std::cout << "Min: (" << bounds.min.x() << ", " << bounds.min.y() << ", " << bounds.min.z() << ")" << std::endl;
        // std::cout << "Max: (" << bounds.max.x() << ", " << bounds.max.y() << ", " << bounds.max.z() << ")" << std::endl;
        // std::cout << "Size: (" << bounds.getExtents().x() << ", " << bounds.getExtents().y() << ", " << bounds.getExtents().z() << ")" << std::endl;
        // std::cout << "==========================" << std::endl;
    }

Medium::~Medium() {
}


//##################  Density field functions for heterogeneous media ##################################
// Returns values in [0,1] representing the spatial density distribution
float Medium::density_field(const Point3f &p) const {

    if (!bounds.contains(p)) {
        return 0.0f;
    }

    // Calcular densidad base según el tipo
    // Nota: Mi escena usa coordenadas Blender (Z-up) (en nori y es altura, en blender es profundidad)
    // comment functions are for cbox tests
    float base_density = 1.0f;
    switch(density_function_type) {
        case 1: // Homogeneous
            base_density = 1.0f;
            break;
        case 2: // Max density at top
            // base_density = exp(-2.3f * std::max(0.0f, (bounds.max.y() - p.y()) / bounds.getExtents().y()));
            base_density = exp(-2.3f * std::max(0.0f, (bounds.max.z() - p.z()) / bounds.getExtents().z()));
            break;
        case 3: // Max density at left side
            // Para cbox (Y-up): igual, no cambia
            base_density = exp(-2.3f * std::max(0.0f, (bounds.max.x() - p.x()) / bounds.getExtents().x()));
            break;
        case 4: // Max density at ground
            // base_density = exp(-16.0f * (std::max(0.0f, (p.y() - bounds.min.y()) / (2.0f * bounds.getExtents().y()))
            //                            + std::max(0.0f, (p.z() - bounds.max.z()) / (2.0f * bounds.getExtents().z()))));
            base_density = exp(-2.3f * std::max(0.0f, (p.z() - bounds.min.z()) / bounds.getExtents().z()));
            break;
        case 5: // Smoke in top corners
            // Para cbox (Y-up): exp(-3.5f * (std::max(0.0f, (bounds.max.y() - p.y()) / (2.0f * bounds.getExtents().y()))
            //                           + std::max(0.0f, (bounds.max.x() - p.x()) / (2.0f * bounds.getExtents().x()))));
            base_density = exp(-3.5f * (std::max(0.0f, (bounds.max.z() - p.z()) / (2.0f * bounds.getExtents().z()))
                              + std::max(0.0f, (bounds.max.x() - p.x()) / (2.0f * bounds.getExtents().x()))));
            break;
        default:
            base_density = 1.0f;
    }

    // Si no hay edge falloff, devolver densidad base directamente
    if (edge_falloff < 0.001f) {
        return base_density;
    }

    // Calcular edge falloff: distancia normalizada al borde más cercano
    Vector3f extents = bounds.getExtents();
    Point3f center = bounds.getCenter();

    // Distancia al centro normalizada por eje
    // 0 = en el borde, 1 = en el centro
    float dx = 1.0f - std::abs(p.x() - center.x()) / (extents.x() * 0.5f);
    float dy = 1.0f - std::abs(p.y() - center.y()) / (extents.y() * 0.5f);
    float dz = 1.0f - std::abs(p.z() - center.z()) / (extents.z() * 0.5f);

    // Usar el mínimo (distancia al borde más cercano)
    float edge_dist = std::min({dx, dy, dz});

    // Aplicar smoothstep para transición suave
    float falloff = smoothstep(0.0f, edge_falloff, edge_dist);

    return base_density * falloff;
}

//##################  Perlin Noise 3D Implementation  ##################################

// Tabla de permutaciónde Ken Perlin (números 0-255 mezclados)
static const int permutation[256] = {
    151,160,137,91,90,15,131,13,201,95,96,53,194,233,7,225,140,36,103,30,69,142,
    8,99,37,240,21,10,23,190,6,148,247,120,234,75,0,26,197,62,94,252,219,203,117,
    35,11,32,57,177,33,88,237,149,56,87,174,20,125,136,171,168,68,175,74,165,71,
    134,139,48,27,166,77,146,158,231,83,111,229,122,60,211,133,230,220,105,92,41,
    55,46,245,40,244,102,143,54,65,25,63,161,1,216,80,73,209,76,132,187,208,89,
    18,169,200,196,135,130,116,188,159,86,164,100,109,198,173,186,3,64,52,217,226,
    250,124,123,5,202,38,147,118,126,255,82,85,212,207,206,59,227,47,16,58,17,182,
    189,28,42,223,183,170,213,119,248,152,2,44,154,163,70,221,153,101,155,167,43,
    172,9,129,22,39,253,19,98,108,110,79,113,224,232,178,185,112,104,218,246,97,
    228,251,34,242,193,238,210,144,12,191,179,162,241,81,51,145,235,249,14,239,
    107,49,192,214,31,181,199,106,157,184,84,204,176,115,121,50,45,127,4,150,254,
    138,236,205,93,222,114,67,29,24,72,243,141,128,195,78,66,215,61,156,180
};

// Función p(i) que accede a la tabla con wrap-around
static inline int p(int i) {
    return permutation[i & 255];
}

float Medium::fade(float t) const {
    return t * t * t * (t * (t * 6.0f - 15.0f) + 10.0f);
}

// Interpolación lineal entre a y b
float Medium::lerp(float t, float a, float b) const {
    return a + t * (b - a);
}

float Medium::smoothstep(float edge0, float edge1, float x) const {
    float t = std::max(0.0f, std::min(1.0f, (x - edge0) / (edge1 - edge0)));
    return t * t * (3.0f - 2.0f * t);
}
// Genera un gradiente pseudo-aleatorio basado en hash y calcula producto punto
float Medium::grad(int hash, float x, float y, float z) const {
    // Usa los 4 bits bajos del hash para seleccionar uno de 12 vectores gradiente
    int h = hash & 15;
    float u = h < 8 ? x : y;
    float v = h < 4 ? y : (h == 12 || h == 14 ? x : z);
    return ((h & 1) == 0 ? u : -u) + ((h & 2) == 0 ? v : -v);
}

// Ruido Perlin crudo en coordenadas (x,y,z), devuelve valor en [-1, 1]
float Medium::perlin_raw(float x, float y, float z) const {
    // Encuentra la celda de la rejilla (coordenadas enteras)
    int X = (int)floor(x) & 255;
    int Y = (int)floor(y) & 255;
    int Z = (int)floor(z) & 255;

    // Coordenadas relativas dentro de la celda [0,1]
    x -= floor(x);
    y -= floor(y);
    z -= floor(z);

    // Curvas de interpolación suave
    float u = fade(x);
    float v = fade(y);
    float w = fade(z);

    // Hash de las 8 esquinas del cubo
    int A  = p(X) + Y;
    int AA = p(A) + Z;
    int AB = p(A + 1) + Z;
    int B  = p(X + 1) + Y;
    int BA = p(B) + Z;
    int BB = p(B + 1) + Z;

    // Interpolación trilineal de los gradientes en las 8 esquinas
    return lerp(w,
        lerp(v,
            lerp(u, grad(p(AA), x, y, z),
                    grad(p(BA), x - 1, y, z)),
            lerp(u, grad(p(AB), x, y - 1, z),
                    grad(p(BB), x - 1, y - 1, z))),
        lerp(v,
            lerp(u, grad(p(AA + 1), x, y, z - 1),
                    grad(p(BA + 1), x - 1, y, z - 1)),
            lerp(u, grad(p(AB + 1), x, y - 1, z - 1),
                    grad(p(BB + 1), x - 1, y - 1, z - 1))));
}

// Ruido Perlin con octavas, devuelve [0, 1]
float Medium::perlin_noise(const Point3f &p) const {
    // Normalizar coordenadas al bounding box
    Vector3f extents = bounds.getExtents();
    float nx = (p.x() - bounds.min.x()) / extents.x();  // [0,1]
    float ny = (p.y() - bounds.min.y()) / extents.y();  // [0,1]
    float nz = (p.z() - bounds.min.z()) / extents.z();  // [0,1]

    // Aplicar escala para el Perlin
    float x = nx * perlin_scale;
    float y = ny * perlin_scale;
    float z = nz * perlin_scale;

    // Acumular octavas (fractal noise)
    float total = 0.0f;
    float amplitude = 1.0f;
    float frequency = 1.0f;
    float maxValue = 0.0f;  // Para normalizar al final

    for (int i = 0; i < perlin_octaves; ++i) {
        total += amplitude * perlin_raw(x * frequency, y * frequency, z * frequency);
        maxValue += amplitude;
        amplitude *= 0.5f;   // Cada octava tiene la mitad de amplitud
        frequency *= 2.0f;   // Cada octava tiene el doble de frecuencia
    }

    // Normalizar de [-maxValue, maxValue] a [0, 1]
    float normalized = (total / maxValue + 1.0f) * 0.5f;
    float stretched = (normalized - 0.5f) * 2.5f + 0.5f;
    return std::max(0.0f, std::min(1.0f, stretched));
}

// Combined density: returns [0,1]
float Medium::medium_density(const Point3f &p) const {
    float field = density_field(p);
    float noise = perlin_noise(p);
    
    //DEBUG PARA VER VALORES DE DENSIDAD Y NOISE
    //static int counter = 0;
    // if (counter++ % 10000 == 0) {
    //       std::cout << "Point: (" << p.x() << ", " << p.y() << ", " << p.z() << ")"
    //                 << " | noise: " << noise
    //                 << " | field: " << field
    //                 << " | density: " << (field * ((1.0f - perlin_weight) + perlin_weight * noise))
    //                 << std::endl;
    // }

    return std::max(0.0f, field * ((1.0f - perlin_weight) + perlin_weight * noise));
}

float Medium::getSigma_t(const Point3f &p) const {
    return medium_density(p) * sigma_t_max;
}

float Medium::getSigma_s(const Point3f &p) const {
    return m_albedo * getSigma_t(p);
}





//##################  Ray-BoundingBox intersection  ##################################

bool Medium::rayIntersect(const Ray3f& ray, float& tEntry, float& tExit) const {
    return bounds.rayIntersect(ray, tEntry, tExit);
}

//##################  Heterogeneous media  ##################################

// TRANSMITTANCE: Calcula la transmitancia del medio a lo largo del rayo.
// Para homogéneo: fórmula analítica T = exp(-sigma_t * d)
// Para heterogéneo: Ratio tracking (método MC)

Color3f Medium::transmittance(const Ray3f &ray, Sampler *sampler, MediumQueryRecord &mRec) const {

    // Caso homogéneo SIN perlin: fórmula analítica
    if (density_function_type == 1 && perlin_weight < 0.001f) {
        float distance = std::min(mRec.tmax, (float)ray.maxt);
        float T = exp(-sigma_t_max * distance);
        return Color3f(T);
    }

    // Caso heterogéneo: Ratio tracking
    float t = Epsilon; // distance along the ray
    float T = 1.0f; // transmittance

    // Majorant estricto: sigma_t_max * factor para evitar que density = 1.0 mate la transmitancia
    const float majorant_factor = 1.1f;
    float majorant = sigma_t_max * majorant_factor;

    // Ratio tracking con majorant estricto
    while (true) {
        // random jump
        float xi = sampler->next1D();
        t -= log(1.0f - xi) / majorant; // sample distance con majorant estricto

        // Termination conditions
        if (t >= mRec.tmax || !bounds.contains(ray(t))) {
            break; // no extinction in that segment
        }

        // sigma_t(p) = medium_density(p) * sigma_t_max
        // Prob de evento real = sigma_t(p) / majorant = medium_density(p) * sigma_t_max / majorant
        // Prob de null event = 1 - prob_real
        float sigma_t_at_p = medium_density(ray(t)) * sigma_t_max;
        T *= 1.0f - (sigma_t_at_p / majorant);

        if (T <= 0.0f)
            return Color3f(0.0f);
    }
    return Color3f(T);
}

// SAMPLE: ¿Ocurre un evento de scattering dentro del medio? ¿Dónde?
// Para homogéneo: muestreo directo con distribución exponencial
// Para heterogéneo: Delta tracking (método MC)
bool Medium::sample(const Ray3f& ray, Sampler* sampler, MediumQueryRecord& mRec) const {

    mRec.isValid = false; // por defecto sin evento

    // Caso homogéneo SIN perlin: muestreo directo (más eficiente)
    if (density_function_type == 1 && perlin_weight < 0.001f) {
        float xi = sampler->next1D();
        float t = -log(1.0f - xi) / sigma_t_max;

        if (t < mRec.tmax && bounds.contains(ray(t))) {
            mRec.isValid = true;
            mRec.p = ray(t);
            return true;
        }
        return false;
    }

    // Caso heterogéneo: Delta tracking
    float t = Epsilon;

    // Majorant estricto para delta tracking
    const float majorant_factor = 1.1f;
    float majorant = sigma_t_max * majorant_factor;

    while (true) {
        float xi = sampler->next1D();
        t -= log(1.0f - xi) / majorant; // desplazamiento con majorant estricto

        if (t >= mRec.tmax || !bounds.contains(ray(t))) {
            break;
        }

        // sigma_t(p) = medium_density(p) * sigma_t_max
        // Prob de evento real = sigma_t(p) / majorant
        float sigma_t_at_p = medium_density(ray(t)) * sigma_t_max;
        if ((sigma_t_at_p / majorant) > sampler->next1D()) {
            mRec.isValid = true;
            mRec.p = ray(t); // scattering happened in p
            return true; // real event
        }
        // Si no, es null event y continuamos
    }
    return false; // no hay evento, el rayo atraviesa el medio
}

float Medium::eval_phase_f(const Vector3f& wo, const Vector3f& wi) const {
    float cosTheta = wo.dot(wi);
    switch (phase_function_type) {
        case 1: // Isotropic
            return 1.0f / (4.0f * M_PI);
        case 2: // Henyey-Greenstein
            float denom = 1 + m_g * m_g - 2 * m_g * cosTheta;
            return (1.0f / (4.0f * M_PI)) * (1 - m_g * m_g) / (denom * std::sqrt(denom));
    }
    return 1.0f / (4.0f * M_PI);
}

std::string Medium::toString() const {
    return tfm::format(
        "Medium[\n"
        "  sigma_t_max = %f,\n"
        "  albedo = %f,\n"
        "  perlin_weight = %f,\n"
        "  perlin_scale = %f,\n"
        "  perlin_octaves = %d,\n"
        "  edge_falloff = %f,\n"
        "  density_type = %d,\n"
        "  phase_type = %d,\n"
        "  g = %f\n"
        "]",
        sigma_t_max,
        m_albedo,
        perlin_weight,
        perlin_scale,
        perlin_octaves,
        edge_falloff,
        density_function_type,
        phase_function_type,
        m_g
    );
}
NORI_REGISTER_CLASS(Medium, "medium")
NORI_NAMESPACE_END
