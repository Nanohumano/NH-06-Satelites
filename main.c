/*
 * Satelites — NANOHUMANO LABS app for ESP32_P4_Launcher (M5Stack Tab5, 1280x720).
 *
 * Radar de cielo: el circulo es el horizonte, el centro es el cenit (justo encima).
 * Muestra los satelites que pasan AHORA sobre Andratx (ISS/estaciones, brillantes "visual",
 * NOAA y la constelacion Starlink ~6500), con SGP4 desde los TLE de Celestrak (WiFi, refresco 3 h).
 * Toca un satelite (radar o lista) para sus datos. Abajo, el proximo paso de la ISS.
 *
 * Args (optional): <lat> <lon> <nombre>   e.g.  39.576 2.420 Andratx
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "nh.h"
#include "sat.c"

#define W UI_W
#define H UI_H
#define PI_F 3.14159265f
#define CAP_SAT 600                                  /* tope de satelites (estaciones+visual+NOAA) */
#define RECOMPUTE_MS 2000                            /* refresco 2 s: menos carga en el nucleo */
#define REFETCH_MS (3 * 3600 * 1000)

#define CX 392
#define CY 404
#define R  292

/* OJO: edu_ui guarda el id del toque en uint8_t (0..255) y 190/191 estan reservados
   (NH_ID_CLOSE / NH_ID_HEADER_BTN). Hay que usar IDs pequeños y distintos. */
enum { ID_DOT = 0, ID_ROW = 40, ID_FILT = 50 };
#define MAXDOT 32                                    /* tope de puntos tocables (array de toques = 48) */

static const char *const DIR8[8] = { "N", "NE", "E", "SE", "S", "SO", "O", "NO" };
static const char *const GRP[4] = { "Estaciones", "Visible", "NOAA", "Starlink" };

static double s_latr = 39.576 * SDEG, s_lonr = 2.420 * SDEG;
static char s_place[40] = "Andratx";
static int s_filter = -1;                            /* -1 todos, o grupo 0..3 */

static papp_mutex_t *s_mx;
static sat_t *s_sat;                                 /* malloc en PSRAM */
static int s_cap, s_nsat;
static int s_sel = -1, s_iss = -1;
static double s_jd;
static int s_have_time, s_loaded;
static int s_recompute_ms;                           /* diagnostico: cuanto tardo el ultimo calculo */
static char s_status[48] = "Descargando satelites...";
static volatile bool s_quit;
static papp_sem_t *s_wake;

static struct { int have, up_now; double t0, tmax, t1, elmax, az0, az1; } s_pass;
static int s_pass_div;

static uint16_t grp_color(int g)
{
    if (g == 0) return C_MINT;                        /* estaciones / ISS */
    if (g == 2) return C_ORANGE;                      /* NOAA */
    if (g == 3) return UI_RGB(0xC9B8FF);              /* Starlink: lila */
    return UI_RGB(0x9FE4FF);                           /* visible: azul claro */
}

/* ── TLE: parseo en streaming (sin arrays grandes en pila) ────────────── */

/* parsea y AÑADE a s_sat a partir de s_nsat; SIN candado (draw solo lee hasta s_nsat, que ya
   solo crece aqui, en el hilo de red). Cede CPU cada bloque para no disparar el watchdog. */
static void parse_tle(char *body, int group, const char *defname)
{
    if (!body) return;
    char *name = NULL, *l1 = NULL, *p = body;
    int since = 0;
    while (*p && s_nsat < s_cap) {
        char *ln = p;
        char *e = p;
        while (*e && *e != '\n' && *e != '\r') e++;
        char *nx = e;
        while (*nx == '\n' || *nx == '\r') nx++;
        if (*e) *e = 0;
        if (ln[0] == '1' && ln[1] == ' ') l1 = ln;
        else if (ln[0] == '2' && ln[1] == ' ' && l1) {
            char nm[22];
            snprintf(nm, sizeof(nm), "%s", (name && *name) ? name : defname);  /* 2LE: sin nombre */
            for (int k = (int)strlen(nm) - 1; k >= 0 && nm[k] == ' '; k--) nm[k] = 0;
            if (sat_init(&s_sat[s_nsat], nm, l1, ln)) {
                s_sat[s_nsat].group = group;
                s_nsat++;                             /* publica incremental; draw omite los no calculados (up=0) */
                if (++since >= 300) { since = 0; papp_delay_ms(1); }
            }
            l1 = NULL; name = NULL;
        } else name = ln;                             /* linea de nombre (3LE) */
        if (nx == p) break;
        p = nx;
    }
}

static int fetch_group(const char *url, int group, int reset, const char *defname)
{
    int st;
    char *js = nh_http_get(url, &st);
    int ok = (st == 200 && js);
    if (reset) { papp_mutex_lock(s_mx); s_nsat = 0; s_sel = -1; s_iss = -1; papp_mutex_unlock(s_mx); }
    int before = s_nsat;
    if (ok) parse_tle(js, group, defname);              /* sin candado, cede CPU */
    papp_mutex_lock(s_mx);
    for (int i = 0; i < s_nsat; i++)
        if (s_iss < 0 && (strstr(s_sat[i].name, "ISS") || strstr(s_sat[i].name, "ZARYA"))) s_iss = i;
    if (s_nsat > 0) { s_loaded = 1; s_status[0] = 0; }
    papp_mutex_unlock(s_mx);
    free(js);
    return s_nsat - before;
}

static bool net_up(void)
{
    const papp_if_net_t *net = papp_net();
    if (!net || net->up(15000) != PAPP_E_OK) return false;
    papp_net_event_t e;
    for (int k = 0; k < 32 && net->poll_event(&e); k++) {}  /* drenaje acotado (no bucle infinito) */
    return true;
}

static double now_jd(void)
{
    int64_t sec;
    if (!papp_utc_time(&sec)) return 0;
    return sec / 86400.0 + 2440587.5;
}

static void find_pass(double jd_now)
{
    s_pass.have = 0; s_pass.up_now = 0;
    if (s_iss < 0) return;
    sat_t t = s_sat[s_iss];
    obs_t o; obs_make(&o, s_latr, s_lonr, 0.05);
    double prev = -90, elmax = -90;
    int inpass = 0, step = 0;
    for (double dt = 0; dt <= 1440.0; dt += 0.5) {
        sat_look2(&t, jd_now + dt / 1440.0, sat_gstime(jd_now + dt / 1440.0), &o);
        if ((++step & 511) == 0) papp_delay_ms(1);
        double el = t.el;
        if (!inpass) {
            if ((prev < 0 && el >= 0) || (dt == 0 && el >= 0)) {
                inpass = 1; s_pass.t0 = dt; s_pass.az0 = t.az; elmax = el;
                if (dt == 0) s_pass.up_now = 1;
            }
        } else {
            if (el > elmax) { elmax = el; s_pass.tmax = dt; }
            if (el < 0) { s_pass.t1 = dt; s_pass.az1 = t.az; s_pass.elmax = elmax; s_pass.have = 1; return; }
        }
        prev = el;
    }
}

/* calcula posiciones (sin candado: mismo hilo que la recarga; lecturas rotas en draw son inocuas) */
static void recompute(void)
{
    double jd = now_jd();
    s_have_time = jd > 0;
    if (jd <= 0) return;
    int64_t t0 = papp_time_us();
    s_jd = jd;
    int n = s_nsat;
    obs_t obs; obs_make(&obs, s_latr, s_lonr, 0.05);
    double g = sat_gstime(jd);
    for (int i = 0; i < n; i++) {
        sat_look2(&s_sat[i], jd, g, &obs);
        if ((i & 511) == 511) papp_delay_ms(1);       /* cede CPU en listas grandes (watchdog) */
    }
    s_pass_div = (s_pass_div + 1) % 8;                  /* el proximo paso de la ISS, cada ~16 s */
    if (s_pass_div == 0 || !s_pass.have) find_pass(jd);
    s_recompute_ms = (int)((papp_time_us() - t0) / 1000);
}

static int net_thread(void *arg)
{
    (void)arg;
    int64_t last_fetch = 0, hb = 0;
    while (!s_quit && !papp_exit_requested()) {
        int64_t tb = papp_time_us();
        if (tb - hb > 3000000) { hb = tb; papp_log("HB net n=%d recms=%d loaded=%d", s_nsat, s_recompute_ms, s_loaded); }
        if (net_up()) {
            int64_t now = papp_time_us();
            if (!s_loaded || now - last_fetch > (int64_t)REFETCH_MS * 1000) {
                fetch_group("https://celestrak.org/NORAD/elements/gp.php?GROUP=stations&FORMAT=tle", 0, 1, "Sat");
                fetch_group("https://celestrak.org/NORAD/elements/gp.php?GROUP=visual&FORMAT=tle", 1, 0, "Sat");
                fetch_group("https://celestrak.org/NORAD/elements/gp.php?GROUP=noaa&FORMAT=tle", 2, 0, "NOAA");
                last_fetch = papp_time_us();
            }
            if (s_loaded) recompute();
        } else {
            papp_mutex_lock(s_mx);
            if (!s_loaded) snprintf(s_status, sizeof(s_status), "Sin WiFi");
            papp_mutex_unlock(s_mx);
        }
        papp_sem_take(s_wake, RECOMPUTE_MS);
    }
    return 0;
}

/* ── geometria ────────────────────────────────────────────────────────── */

static void sky_px(double az, double el, float *x, float *y)
{
    float rr = (float)(R * (90.0 - el) / 90.0);
    float a = (float)(az * SDEG);
    *x = CX + rr * sinf(a);
    *y = CY - rr * cosf(a);
}

static int dir8(double az) { return ((int)floor((az + 22.5) / 45.0)) % 8; }
static int visible_here(const sat_t *s) { return s->up && (s_filter < 0 || s->group == s_filter); }

/* ── dibujo ───────────────────────────────────────────────────────────── */

#define NTOP 5
static int s_top[NTOP], s_ntop, s_nup;
static int s_lab[12][4], s_nlab;
static int s_dotsat[MAXDOT], s_ndot;                 /* mapa id-de-punto -> indice de satelite */

static void dot_hit(int sat, float x, float y)       /* registra un punto tocable (id compacto) */
{
    if (s_ndot >= MAXDOT) return;
    s_dotsat[s_ndot] = sat;
    ui_hit((int)x - 18, (int)y - 18, 36, 36, ID_DOT + s_ndot, UI_TAP);
    s_ndot++;
}

static void label(float x, float y, const char *t, const ui_font_t *f, uint16_t c)
{
    int w = ui_text_w(f, t), h = ui_line_h(f) - 6;
    int lx = (int)x + 14, ly = (int)y - h / 2;
    ui_text_l(f, lx, ly + h / 2, t, c);
    if (s_nlab < 12) { s_lab[s_nlab][0] = lx; s_lab[s_nlab][1] = ly; s_lab[s_nlab][2] = lx + w; s_lab[s_nlab][3] = ly + h; s_nlab++; }
}

static void scan_visible(void)                        /* cuenta los visibles y saca el top-5 por elevacion */
{
    s_nup = 0; s_ntop = 0;
    float topel[NTOP];
    for (int i = 0; i < s_nsat; i++) {
        if (!visible_here(&s_sat[i])) continue;
        s_nup++;
        float e = (float)s_sat[i].el;
        if (s_ntop < NTOP) {
            int j = s_ntop++;
            while (j > 0 && topel[j - 1] < e) { topel[j] = topel[j - 1]; s_top[j] = s_top[j - 1]; j--; }
            topel[j] = e; s_top[j] = i;
        } else if (e > topel[NTOP - 1]) {
            int j = NTOP - 1;
            while (j > 0 && topel[j - 1] < e) { topel[j] = topel[j - 1]; s_top[j] = s_top[j - 1]; j--; }
            topel[j] = e; s_top[j] = i;
        }
    }
}

static void draw_scope(void)
{
    s_nlab = 0;
    s_ndot = 0;
    ui_disc(CX, CY, R + 6, C_BORDER, 255);
    ui_disc(CX, CY, R + 2, UI_RGB(0x07131A), 255);
    for (int e = 0; e <= 90; e += 30) {
        float rr = R * (90 - e) / 90.f;
        if (rr < 2) { ui_disc(CX, CY, 3, C_MINT, 255); continue; }
        for (int k = 0; k < 120; k++) {
            float a = k * 2 * PI_F / 120;
            ui_disc(CX + cosf(a) * rr, CY + sinf(a) * rr, e == 0 ? 1.6f : 1.2f, e == 0 ? C_MINT : C_BORDER, 255);
        }
        char b[12]; snprintf(b, sizeof(b), "%d", e);
        ui_text_l(ui_small, CX + 6, CY - (int)rr - 2, b, C_FAINT);
    }
    ui_line(CX - R, CY, CX + R, CY, 1, C_BORDER);
    ui_line(CX, CY - R, CX, CY + R, 1, C_BORDER);
    ui_text_c(ui_med, CX, CY - R - 18 + 34, "N", C_MINT);
    ui_text_c(ui_med, CX, CY + R + 18, "S", C_FAINT);
    ui_text_c(ui_med, CX + R + 16, CY + 10, "E", C_FAINT);
    ui_text_c(ui_med, CX - R - 16, CY + 10, "O", C_FAINT);

    if (!s_loaded) { ui_text_c(ui_med, CX, CY, s_status[0] ? s_status : "Cargando...", C_FAINT); return; }
    if (!s_have_time) { ui_text_c(ui_small, CX, CY, "Esperando la hora (NTP)", C_FAINT); return; }

    float x, y;
    /* puntos de todos los visibles */
    for (int i = 0; i < s_nsat; i++) {
        if (!visible_here(&s_sat[i]) || i == s_sel) continue;
        sky_px(s_sat[i].az, s_sat[i].el, &x, &y);
        uint16_t c = grp_color(s_sat[i].group);
        if (i == s_iss) { ui_disc(x, y, 11, c, 70); ui_disc(x, y, 7, c, 255); }
        else ui_disc(x, y, 5, c, 255);
        dot_hit(i, x, y);
    }
    /* ISS y seleccionado con etiqueta */
    if (s_iss >= 0 && visible_here(&s_sat[s_iss]) && s_iss != s_sel) {
        sky_px(s_sat[s_iss].az, s_sat[s_iss].el, &x, &y);
        label(x, y, s_sat[s_iss].name, ui_small, C_TEXT);
    }
    if (s_sel >= 0 && s_sel < s_nsat && s_sat[s_sel].up) {
        sky_px(s_sat[s_sel].az, s_sat[s_sel].el, &x, &y);
        ui_disc(x, y, 18, C_MINT, 50); ui_disc(x, y, 7, C_MINT, 255);
        label(x, y, s_sat[s_sel].name, ui_small, C_MINT);
        dot_hit(s_sel, x, y);
    }
    if (s_nup == 0) ui_text_c(ui_small, CX, CY - 40, "Ningun satelite sobre el horizonte", C_FAINT);
}

static void draw_side(void)
{
    const int x0 = 724, w = W - 24 - x0;
    const char *fl[4] = { "Todos", "ISS", "Visible", "NOAA" };
    const int fg[4] = { -1, 0, 1, 2 };
    for (int i = 0; i < 4; i++) {
        int bw = (w - 30) / 4, bx = x0 + i * (bw + 10);
        bool on = (i == 1) ? (s_iss >= 0 && s_sel == s_iss) : (s_filter == fg[i]);
        ui_rrect(bx, 104, bw, 50, 12, ui_pressed_color(ID_FILT + i, on ? C_MINT : C_RAISED));
        ui_text_c(ui_small, bx + bw / 2, 129, fl[i], on ? C_INK : C_DIM);
        ui_hit(bx, 98, bw, 62, ID_FILT + i, UI_TAP);
    }

    nh_card(x0, 170, w, 170);
    char b[96];
    if (s_sel < 0 || s_sel >= s_nsat) {
        nh_text_spaced(ui_small, x0 + 24, 200, "SATELITE", C_MINT, 3);
        ui_text_c(ui_med, x0 + w / 2, 258, "Toca un satelite", C_DIM);
        ui_text_c(ui_small, x0 + w / 2, 300, "en el radar o en la lista", C_FAINT);
    } else {
        const sat_t *s = &s_sat[s_sel];
        ui_text_l(ui_large, x0 + 24, 212, s->name, C_TEXT);
        ui_text_r(ui_small, x0 + w - 24, 212, GRP[s->group], grp_color(s->group));
        int y = 262;
        snprintf(b, sizeof(b), "%.0f grados", s->el);
        ui_text_l(ui_small, x0 + 24, y, "Elevacion", C_FAINT);
        ui_text_l(ui_med, x0 + 150, y, s->up ? b : "bajo el horizonte", s->up ? C_MINT : C_FAINT);
        y += 42;
        snprintf(b, sizeof(b), "%.0f  %s", s->az, DIR8[dir8(s->az)]);
        ui_text_l(ui_small, x0 + 24, y, "Azimut", C_FAINT);
        ui_text_l(ui_med, x0 + 150, y, b, C_TEXT);
        snprintf(b, sizeof(b), "%.0f km", s->rng);
        ui_text_r(ui_small, x0 + w - 24, y, b, C_DIM);
    }

    nh_card(x0, 352, w, 118);
    nh_text_spaced(ui_small, x0 + 24, 380, "ISS - PROXIMO PASO", C_MINT, 3);
    if (s_pass.have || s_pass.up_now) {
        if (s_pass.up_now) snprintf(b, sizeof(b), "AHORA  -  max %.0f grados", s_pass.elmax);
        else {
            int m = (int)(s_pass.t0 + 0.5);
            if (m < 60) snprintf(b, sizeof(b), "en %d min  -  max %.0f grados", m, s_pass.elmax);
            else snprintf(b, sizeof(b), "en %dh %02dm  -  max %.0f grados", m / 60, m % 60, s_pass.elmax);
        }
        ui_text_l(ui_med, x0 + 24, 424, b, C_TEXT);
        int dur = (int)(s_pass.t1 - s_pass.t0 + 0.5);
        snprintf(b, sizeof(b), "de %s a %s  -  dura %d min", DIR8[dir8(s_pass.az0)], DIR8[dir8(s_pass.az1)], dur);
        ui_text_l(ui_small, x0 + 24, 456, b, C_DIM);
    } else ui_text_l(ui_small, x0 + 24, 428, s_iss < 0 ? "ISS no encontrada" : "sin pasos en 24 h", C_FAINT);

    nh_card(x0, 482, w, H - 20 - 482);
    nh_text_spaced(ui_small, x0 + 24, 510, "SOBRE EL HORIZONTE", C_MINT, 3);
    snprintf(b, sizeof(b), "%d", s_nup);
    ui_text_r(ui_small, x0 + w - 24, 510, b, C_FAINT);
    for (int r = 0; r < s_ntop; r++) {
        int i = s_top[r], y = 548 + r * 36;
        const sat_t *s = &s_sat[i];
        bool sel = i == s_sel;
        if (sel) ui_rrect(x0 + 10, y - 17, w - 20, 34, 8, C_RAISED);
        ui_disc(x0 + 28, y, 5, grp_color(s->group), 255);
        ui_text_l(ui_small, x0 + 44, y, s->name, sel ? C_MINT : C_TEXT);
        snprintf(b, sizeof(b), "%.0f  %s", s->el, DIR8[dir8(s->az)]);
        ui_text_r(ui_small, x0 + w - 24, y, b, C_DIM);
        ui_hit(x0 + 10, y - 18, w - 20, 36, ID_ROW + r, UI_TAP);
    }
    if (s_ntop == 0) ui_text_c(ui_small, x0 + w / 2, 560, s_loaded ? "Nada a la vista ahora" : "Cargando...", C_FAINT);
}

static void draw(papp_surface_t *s)
{
    papp_mutex_lock(s_mx);
    scan_visible();
    nh_begin(s);
    char sub[72];
    if (s_status[0]) snprintf(sub, sizeof(sub), "%s", s_status);
    else snprintf(sub, sizeof(sub), "%s  -  %d a la vista  -  %d sats", s_place, s_nup, s_nsat);
    nh_header("Satelites", sub, NULL);
    draw_scope();
    draw_side();
    papp_mutex_unlock(s_mx);
    ui_end(s);
}

static void act(int id, int x)
{
    (void)x;
    if (id == NH_ID_CLOSE) { s_quit = true; return; }
    papp_mutex_lock(s_mx);
    if (id >= ID_FILT && id < ID_FILT + 4) {
        int f = id - ID_FILT;
        if (f == 1) {                                 /* boton ISS: ir a la ISS y mostrar su ficha */
            s_filter = -1;
            if (s_iss >= 0) s_sel = s_iss;
        } else {
            int g[4] = { -1, 0, 1, 2 };
            s_filter = g[f];
        }
    } else if (id >= ID_ROW && id < ID_ROW + NTOP) {
        int r = id - ID_ROW;
        if (r < s_ntop) s_sel = (s_sel == s_top[r]) ? -1 : s_top[r];
    } else if (id >= ID_DOT && id < ID_DOT + s_ndot) {
        int i = s_dotsat[id - ID_DOT];
        if (i < s_nsat) s_sel = (s_sel == i) ? -1 : i;
    }
    papp_mutex_unlock(s_mx);
}

int main(int argc, char **argv)
{
    if (argc >= 3) { s_latr = atof(argv[1]) * SDEG; s_lonr = atof(argv[2]) * SDEG; }
    if (argc >= 4) snprintf(s_place, sizeof(s_place), "%s", argv[3]);
    papp_surface_t *s = ui_open();
    if (!s) return 1;
    for (s_cap = CAP_SAT; s_cap >= 300; s_cap /= 2) {         /* reservar en PSRAM, con reserva */
        s_sat = malloc((size_t)s_cap * sizeof(sat_t));
        if (s_sat) break;
    }
    if (!s_sat) return 1;
    s_mx = papp_mutex_create(false);
    s_wake = papp_sem_create(0, 1);
    papp_thread_cfg_t tc = { .name = "sat_net", .stack_size = 16384, .prio = PAPP_PRIO_NORMAL, .core = -1 };
    papp_thread_t *th = papp_thread_create(net_thread, NULL, &tc);

    int64_t hb = 0;
    uint32_t prev = 0;
    while (!papp_exit_requested() && !s_quit) {
        ui_touch(s, act);
        papp_gamepad_t g;                             /* mando (para inyectar toques en pruebas) */
        uint32_t b = papp_input_gamepad(0, &g) ? g.buttons : 0, hit = b & ~prev;
        prev = b;
        if (hit & PAPP_BTN_A) act(ID_FILT + 1, 0);               /* ISS */
        if (hit & PAPP_BTN_LEFT) act(ID_FILT + 0, 0);            /* Todos */
        if (hit & PAPP_BTN_RIGHT) act(ID_FILT + 2, 0);           /* Visible */
        if (hit & (PAPP_BTN_UP | PAPP_BTN_DOWN)) {               /* mover seleccion por la lista */
            papp_mutex_lock(s_mx);
            int cur = -1, n = s_ntop;
            for (int r = 0; r < n; r++) if (s_top[r] == s_sel) cur = r;
            papp_mutex_unlock(s_mx);
            if (n > 0) act(ID_ROW + (hit & PAPP_BTN_DOWN ? (cur + 1) % n : (cur <= 0 ? n - 1 : cur - 1)), 0);
        }
        draw(s);
        int64_t now = papp_time_us();
        if (now - hb > 3000000) { hb = now; papp_log("HB ui sel=%d filt=%d nup=%d", s_sel, s_filter, s_nup); }
        papp_delay_ms(80);
    }
    s_quit = true;
    papp_sem_give(s_wake);
    if (th) papp_thread_join(th, 20000, NULL);
    free(s_sat);
    return 0;
}
