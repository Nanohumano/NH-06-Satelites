/*
 * sat.c — SGP4 (near-earth) + angulos de observacion (az/el), para la app Satelites.
 * Validado en PC contra la libreria python 'sgp4' (ISS a ~0,5 km; az/el exacto en nadir=90 deg).
 * Modelo gravitatorio WGS72 (el estandar de los TLE). Solo orbita baja (periodo < 225 min).
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define SPI   3.14159265358979323846
#define S2PI  (2.0 * SPI)
#define SDEG  (SPI / 180.0)
#define SX2O3 (2.0 / 3.0)
#define SXKE  0.074366916133173408      /* 60/sqrt(SRE^3/SMU), WGS72 (constante, sin sqrt por llamada) */
static double scube(double x) { return x * x * x; }
/* WGS72 */
#define SMU   398600.8
#define SRE   6378.135
#define SJ2   0.001082616
#define SJ3   (-0.00000253881)
#define SJ4   (-0.00000165597)

typedef struct {
    char name[22];
    int  group;                 /* 0 estaciones(ISS), 1 visual, 2 NOAA */
    int  ok, isimp;
    double jdepoch, bstar, inclo, nodeo, ecco, argpo, mo, no_kozai;
    /* derivados del init */
    double no, con41, cc1, cc4, cc5, d2, d3, d4, delmo, eta, argpdot, omgcof,
           sinmao, t2cof, t3cof, t4cof, t5cof, x1mth2, x7thm1, mdot, nodedot,
           xlcof, xmcof, nodecf, aycof, xno23;
    /* resultado en vivo */
    double az, el, rng;
    int    up;
} sat_t;

static double sat_jday(int yr, int mon, int day, int hr, int mi, double se)
{
    return 367.0 * yr - floor((7 * (yr + floor((mon + 9) / 12.0))) * 0.25)
         + floor(275 * mon / 9.0) + day + 1721013.5
         + ((se / 60.0 + mi) / 60.0 + hr) / 24.0;
}

/* campo exponencial de TLE, p.ej. " 10372-3" -> 0.10372e-3 */
static double sat_pexp(const char *f, int len)
{
    char buf[16];
    int n = 0;
    for (int i = 0; i < len && n < 15; i++) if (f[i] != ' ') buf[n++] = f[i];
    buf[n] = 0;
    if (!n) return 0.0;
    double sign = 1.0;
    char *p = buf;
    if (*p == '+' || *p == '-') { if (*p == '-') sign = -1.0; p++; }
    char mant[16]; int m = 0;
    while (*p && !(p[0] == '+' || p[0] == '-')) mant[m++] = *p++;
    mant[m] = 0;
    int ex = atoi(p);
    double man = atof(mant);
    return sign * (man / pow(10.0, (double)m)) * pow(10.0, (double)ex);
}

static double sat_fld(const char *s, int a, int b)   /* columnas [a,b) como double */
{
    char buf[24]; int n = 0;
    for (int i = a; i < b && n < 23; i++) buf[n++] = s[i];
    buf[n] = 0;
    return atof(buf);
}

static int sat_init(sat_t *s, const char *name, const char *l1, const char *l2)
{
    memset(s, 0, sizeof(*s));
    if (strlen(l1) < 63 || strlen(l2) < 63 || l1[0] != '1' || l2[0] != '2') return 0;
    snprintf(s->name, sizeof(s->name), "%s", name);
    int yy = (int)sat_fld(l1, 18, 20);
    double doy = sat_fld(l1, 20, 32);
    int year = yy < 57 ? 2000 + yy : 1900 + yy;
    s->jdepoch = sat_jday(year, 1, 1, 0, 0, 0.0) - 1.0 + doy;
    s->bstar = sat_pexp(l1 + 53, 8);
    s->inclo = sat_fld(l2, 8, 16) * SDEG;
    s->nodeo = sat_fld(l2, 17, 25) * SDEG;
    char ec[12]; ec[0] = '0'; ec[1] = '.';
    for (int i = 0; i < 7; i++) ec[2 + i] = l2[26 + i];
    ec[9] = 0;
    s->ecco = atof(ec);
    s->argpo = sat_fld(l2, 34, 42) * SDEG;
    s->mo = sat_fld(l2, 43, 51) * SDEG;
    double nrev = sat_fld(l2, 52, 63);
    s->no_kozai = nrev * S2PI / 1440.0;
    if (s->no_kozai <= 0) return 0;
    if (S2PI / s->no_kozai > 225.0) return 0;        /* fuera: orbita alta (no near-earth) */

    const double XKE = SXKE, J3OJ2 = SJ3 / SJ2;
    double ss = 78.0 / SRE + 1.0;
    double qzms2t = pow((120.0 - 78.0) / SRE, 4.0);
    double a1 = pow(XKE / s->no_kozai, SX2O3);
    double cosio = cos(s->inclo), theta2 = cosio * cosio;
    double x3thm1 = 3.0 * theta2 - 1.0;
    double eosq = s->ecco * s->ecco, betao2 = 1.0 - eosq, betao = sqrt(betao2);
    double del1 = 1.5 * SJ2 * x3thm1 / (a1 * a1 * betao * betao2);
    double ao = a1 * (1.0 - del1 * (1.0 / 3.0 + del1 * (1.0 + 134.0 / 81.0 * del1)));
    double delo = 1.5 * SJ2 * x3thm1 / (ao * ao * betao * betao2);
    s->no = s->no_kozai / (1.0 + delo);
    ao = pow(XKE / s->no, SX2O3);
    double sinio = sin(s->inclo);
    double po = ao * betao2, con42 = 1.0 - 5.0 * theta2;
    s->con41 = -con42 - theta2 - theta2;
    s->x1mth2 = 1.0 - theta2;
    s->x7thm1 = 7.0 * theta2 - 1.0;
    double posq = po * po, rp = ao * (1.0 - s->ecco);
    s->isimp = rp < (220.0 / SRE + 1.0) ? 1 : 0;
    double sfour = ss, qzms24 = qzms2t, perige = (rp - 1.0) * SRE;
    if (perige < 156.0) {
        sfour = perige - 78.0;
        if (perige < 98.0) sfour = 20.0;
        qzms24 = pow((120.0 - sfour) / SRE, 4.0);
        sfour = sfour / SRE + 1.0;
    }
    double pinvsq = 1.0 / posq, tsi = 1.0 / (ao - sfour);
    s->eta = ao * s->ecco * tsi;
    double etasq = s->eta * s->eta, eeta = s->ecco * s->eta, psisq = fabs(1.0 - etasq);
    double coef = qzms24 * pow(tsi, 4.0), coef1 = coef / pow(psisq, 3.5);
    double cc2 = coef1 * s->no * (ao * (1.0 + 1.5 * etasq + eeta * (4.0 + etasq)) +
                 0.375 * SJ2 * tsi / psisq * s->con41 * (8.0 + 3.0 * etasq * (8.0 + etasq)));
    s->cc1 = cc2 * s->bstar;
    double cc3 = 0.0;
    if (s->ecco > 1.0e-4) cc3 = -2.0 * coef * tsi * J3OJ2 * s->no * sinio / s->ecco;
    s->cc4 = 2.0 * s->no * coef1 * ao * betao2 * (s->eta * (2.0 + 0.5 * etasq) +
             s->ecco * (0.5 + 2.0 * etasq) -
             SJ2 * tsi / (ao * psisq) * (-3.0 * s->con41 * (1.0 - 2.0 * eeta + etasq * (1.5 - 0.5 * eeta)) +
             0.75 * s->x1mth2 * (2.0 * etasq - eeta * (1.0 + etasq)) * cos(2.0 * s->argpo)));
    s->cc5 = 2.0 * coef1 * ao * betao2 * (1.0 + 2.75 * (etasq + eeta) + eeta * etasq);
    double temp1 = 1.5 * SJ2 * pinvsq * s->no;
    double temp2 = 0.5 * temp1 * SJ2 * pinvsq;
    double temp3 = -0.46875 * SJ4 * pinvsq * pinvsq * s->no;
    s->mdot = s->no + 0.5 * temp1 * betao * s->con41 +
              0.0625 * temp2 * betao * (13.0 - 78.0 * theta2 + 137.0 * theta2 * theta2);
    s->argpdot = -0.5 * temp1 * con42 + 0.0625 * temp2 * (7.0 - 114.0 * theta2 + 395.0 * theta2 * theta2) +
                 temp3 * (3.0 - 36.0 * theta2 + 49.0 * theta2 * theta2);
    double xhdot1 = -temp1 * cosio;
    s->nodedot = xhdot1 + (0.5 * temp2 * (4.0 - 19.0 * theta2) + 2.0 * temp3 * (3.0 - 7.0 * theta2)) * cosio;
    s->omgcof = s->bstar * cc3 * cos(s->argpo);
    s->xmcof = (s->ecco > 1.0e-4) ? -SX2O3 * coef * s->bstar / eeta : 0.0;
    s->nodecf = 3.5 * betao2 * xhdot1 * s->cc1;
    s->t2cof = 1.5 * s->cc1;
    double den = fabs(cosio + 1.0) > 1.5e-12 ? (cosio + 1.0) : 1.5e-12;
    s->xlcof = -0.25 * J3OJ2 * sinio * (3.0 + 5.0 * cosio) / den;
    s->aycof = -0.5 * J3OJ2 * sinio;
    s->delmo = scube(1.0 + s->eta * cos(s->mo));
    s->sinmao = sin(s->mo);
    s->xno23 = pow(XKE / s->no, SX2O3);              /* constante por satelite: fuera del bucle */
    s->d2 = s->d3 = s->d4 = s->t3cof = s->t4cof = s->t5cof = 0.0;
    if (!s->isimp) {
        double cc1sq = s->cc1 * s->cc1;
        s->d2 = 4.0 * ao * tsi * cc1sq;
        double tt = s->d2 * tsi * s->cc1 / 3.0;
        s->d3 = (17.0 * ao + sfour) * tt;
        s->d4 = 0.5 * tt * ao * tsi * (221.0 * ao + 31.0 * sfour) * s->cc1;
        s->t3cof = s->d2 + 2.0 * cc1sq;
        s->t4cof = 0.25 * (3.0 * s->d3 + s->cc1 * (12.0 * s->d2 + 10.0 * cc1sq));
        s->t5cof = 0.2 * (3.0 * s->d4 + 12.0 * s->cc1 * s->d3 + 6.0 * s->d2 * s->d2 +
                   15.0 * cc1sq * (2.0 * s->d2 + cc1sq));
    }
    s->ok = 1;
    return 1;
}

/* posicion en TEME (km) para tsince minutos; 0 ok, -1 error */
static int sat_pos(const sat_t *s, double tsince, double r[3])
{
    double xmdf = s->mo + s->mdot * tsince;
    double argpdf = s->argpo + s->argpdot * tsince;
    double nodedf = s->nodeo + s->nodedot * tsince;
    double argpm = argpdf, mm = xmdf;
    double t2 = tsince * tsince;
    double nodem = nodedf + s->nodecf * t2;
    double tempa = 1.0 - s->cc1 * tsince;
    double tempe = s->bstar * s->cc4 * tsince;
    double templ = s->t2cof * t2;
    if (!s->isimp) {
        double delomg = s->omgcof * tsince;
        double delm = s->xmcof * (scube(1.0 + s->eta * cos(xmdf)) - s->delmo);
        double temp = delomg + delm;
        mm = xmdf + temp;
        argpm = argpdf - temp;
        double t3 = t2 * tsince, t4 = t3 * tsince;
        tempa = tempa - s->d2 * t2 - s->d3 * t3 - s->d4 * t4;
        tempe = tempe + s->bstar * s->cc5 * (sin(mm) - s->sinmao);
        templ = templ + s->t3cof * t3 + t4 * (s->t4cof + tsince * s->t5cof);
    }
    double em = s->ecco, inclm = s->inclo;
    double am = s->xno23 * tempa * tempa;
    em = em - tempe;
    if (em < 1.0e-6) em = 1.0e-6;
    mm = mm + s->no * templ;
    double xlm = mm + argpm + nodem;
    nodem = fmod(nodem, S2PI);
    argpm = fmod(argpm, S2PI);
    xlm = fmod(xlm, S2PI);
    mm = fmod(xlm - argpm - nodem, S2PI);
    double sinim = sin(inclm), cosim = cos(inclm);
    double ep = em, xincp = inclm, argpp = argpm, nodep = nodem, mp = mm;
    double sinip = sinim, cosip = cosim;
    double axnl = ep * cos(argpp);
    double temp = 1.0 / (am * (1.0 - ep * ep));
    double aynl = ep * sin(argpp) + temp * s->aycof;
    double xl = mp + argpp + nodep + temp * s->xlcof * axnl;
    double u = fmod(xl - nodep, S2PI);
    double eo1 = u, tem5 = 1.0, sineo1 = 0, coseo1 = 0;
    for (int it = 0; it < 10; it++) {
        sineo1 = sin(eo1); coseo1 = cos(eo1);
        tem5 = (u - aynl * coseo1 + axnl * sineo1 - eo1) / (1.0 - coseo1 * axnl - sineo1 * aynl);
        if (tem5 >= 0.95) tem5 = 0.95; else if (tem5 <= -0.95) tem5 = -0.95;
        eo1 += tem5;
        if (fabs(tem5) < 1.0e-12) break;
    }
    double ecose = axnl * coseo1 + aynl * sineo1;
    double esine = axnl * sineo1 - aynl * coseo1;
    double el2 = axnl * axnl + aynl * aynl;
    double pl = am * (1.0 - el2);
    if (pl < 0.0) return -1;
    double rl = am * (1.0 - ecose);
    double betal = sqrt(1.0 - el2);
    temp = esine / (1.0 + betal);
    double sinu = am / rl * (sineo1 - aynl - axnl * temp);
    double cosu = am / rl * (coseo1 - axnl + aynl * temp);
    double su = atan2(sinu, cosu);
    double sin2u = (cosu + cosu) * sinu, cos2u = 1.0 - 2.0 * sinu * sinu;
    temp = 1.0 / pl;
    double temp1 = 0.5 * SJ2 * temp, temp2 = temp1 * temp;
    double mrt = rl * (1.0 - 1.5 * temp2 * betal * s->con41) + 0.5 * temp1 * s->x1mth2 * cos2u;
    su = su - 0.25 * temp2 * s->x7thm1 * sin2u;
    double xnode = nodep + 1.5 * temp2 * cosip * sin2u;
    double xinc = xincp + 1.5 * temp2 * cosip * sinip * cos2u;
    double sinsu = sin(su), cossu = cos(su);
    double snod = sin(xnode), cnod = cos(xnode);
    double sini = sin(xinc), cosi = cos(xinc);
    double xmx = -snod * cosi, xmy = cnod * cosi;
    double ux = xmx * sinsu + cnod * cossu;
    double uy = xmy * sinsu + snod * cossu;
    double uz = sini * sinsu;
    r[0] = mrt * ux * SRE; r[1] = mrt * uy * SRE; r[2] = mrt * uz * SRE;
    return 0;
}

static double sat_gstime(double jd)
{
    double t = (jd - 2451545.0) / 36525.0;
    double g = -6.2e-6 * t * t * t + 0.093104 * t * t +
               (876600.0 * 3600.0 + 8640184.812866) * t + 67310.54841;
    g = fmod(g * SDEG / 240.0, S2PI);
    if (g < 0) g += S2PI;
    return g;
}

/* observador precalculado (ECEF y senos/cosenos de lat/lon): constante para todos los satelites */
typedef struct { double sp, cp, sl, cl, ox, oy, oz; } obs_t;

static void obs_make(obs_t *o, double lat, double lon, double h)
{
    o->sp = sin(lat); o->cp = cos(lat); o->sl = sin(lon); o->cl = cos(lon);
    double a = 6378.137, f = 1.0 / 298.257223563, e2 = f * (2.0 - f);
    double N = a / sqrt(1.0 - e2 * o->sp * o->sp);
    o->ox = (N + h) * o->cp * o->cl;
    o->oy = (N + h) * o->cp * o->sl;
    o->oz = (N * (1.0 - e2) + h) * o->sp;
}

/* version rapida: g (hora sideral) y observador ya calculados una sola vez por el que llama */
static void sat_look2(sat_t *s, double jd, double g, const obs_t *o)
{
    double r[3];
    if (!s->ok || sat_pos(s, (jd - s->jdepoch) * 1440.0, r) != 0) { s->up = 0; s->el = -90; return; }
    double cg = cos(g), sg = sin(g);
    double ex = cg * r[0] + sg * r[1], ey = -sg * r[0] + cg * r[1], ez = r[2];
    double dx = ex - o->ox, dy = ey - o->oy, dz = ez - o->oz;
    double rZ = o->cp * o->cl * dx + o->cp * o->sl * dy + o->sp * dz;
    double rng = sqrt(dx * dx + dy * dy + dz * dz);
    double el = asin(rZ / rng) / SDEG;
    double rS = o->sp * o->cl * dx + o->sp * o->sl * dy - o->cp * dz;
    double rE = -o->sl * dx + o->cl * dy;
    double az = atan2(rE, -rS) / SDEG;
    if (az < 0) az += 360.0;
    s->az = az; s->el = el; s->rng = rng; s->up = el > 0 ? 1 : 0;
}

/* conveniencia (una llamada suelta, p.ej. busqueda de pasos): calcula g y observador aqui */
static void sat_look(sat_t *s, double jd, double lat, double lon, double h)
{
    obs_t o; obs_make(&o, lat, lon, h);
    sat_look2(s, jd, sat_gstime(jd), &o);
}

/* sub-punto (lat/lon en grados) del satelite, para el mapa */
static int sat_subpoint(const sat_t *s, double jd, double *lat, double *lon)
{
    double r[3];
    if (!s->ok || sat_pos(s, (jd - s->jdepoch) * 1440.0, r) != 0) return -1;
    double g = sat_gstime(jd);
    double ex = cos(g) * r[0] + sin(g) * r[1];
    double ey = -sin(g) * r[0] + cos(g) * r[1];
    *lat = atan2(r[2], sqrt(ex * ex + ey * ey)) / SDEG;
    *lon = atan2(ey, ex) / SDEG;
    return 0;
}
