/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The display equation of the generic mass-transfer coefficient model
// (MassTransferEquationLatex): every valid switch combination times every
// capacity-factor mode times {sphere, slab, cylinder} against a golden list
// written from the fragment table (the composer may only use descriptor
// strings), plus the activation-energy forms, the layer's shape and the
// descriptor shape.

#include <gtest/gtest.h>

#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "adsim/equations/mass_transfer_model.h"
#include "adsim/objects/model_kinds.h"
#include "adsim/objects/porous_media.h"

using namespace adsim;

namespace {

struct Golden {
  const char* on;     // comma-separated switches
  const char* mode;   // capacity-factor mode tag
  const char* shape;  // "sphere", "slab" or "cylinder"
  const char* latex;
};

// 31 switch sets (15 of film/macropore/micropore/lumped; each of the 8 with
// macropore with molecular, Knudsen or both) x 2 modes x 3 shapes; activation
// energies 0; no film correlation (ShowsTheLayersFilmCorrelation has it).
const std::vector<Golden>& GoldenList() {
  static const std::vector<Golden> g{
    {"film", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,knudsen", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,knudsen", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,knudsen", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,knudsen", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,knudsen", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,knudsen", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,knudsen", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,knudsen", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,knudsen", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,knudsen", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,knudsen", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,knudsen", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"micropore", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{c,i} &= D_{c0}\end{aligned})"},
    {"micropore", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{c,i} &= D_{c0}\end{aligned})"},
    {"micropore", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{c,i} &= D_{c0}\end{aligned})"},
    {"micropore", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{c,i} &= D_{c0}\end{aligned})"},
    {"micropore", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{c,i} &= D_{c0}\end{aligned})"},
    {"micropore", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{c,i} &= D_{c0}\end{aligned})"},
    {"lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{1}{k_{L,i}} \\ k_{L,i} &= k\end{aligned})"},
    {"lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{1}{k_{L,i}} \\ k_{L,i} &= k\end{aligned})"},
    {"lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{1}{k_{L,i}} \\ k_{L,i} &= k\end{aligned})"},
    {"lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{1}{k_{L,i}} \\ k_{L,i} &= k\end{aligned})"},
    {"lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{1}{k_{L,i}} \\ k_{L,i} &= k\end{aligned})"},
    {"lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{1}{k_{L,i}} \\ k_{L,i} &= k\end{aligned})"},
    {"film,macropore,molecular", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,knudsen", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,knudsen", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,knudsen", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,knudsen", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,knudsen", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,knudsen", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,micropore", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,micropore", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,micropore", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,micropore", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,micropore", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,micropore", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,micropore", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,micropore", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,micropore", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,micropore", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,micropore", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,micropore", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,knudsen,micropore", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,knudsen,micropore", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,knudsen,micropore", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,knudsen,micropore", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,knudsen,micropore", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,knudsen,micropore", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,micropore", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,micropore", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,micropore", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,micropore", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,micropore", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,micropore", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} + \frac{1}{k_{L,i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} + \frac{1}{k_{L,i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} + \frac{1}{k_{L,i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} + \frac{1}{k_{L,i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} + \frac{1}{k_{L,i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} + \frac{1}{k_{L,i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,knudsen,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} + \frac{1}{k_{L,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,knudsen,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} + \frac{1}{k_{L,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,knudsen,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} + \frac{1}{k_{L,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,knudsen,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} + \frac{1}{k_{L,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,knudsen,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} + \frac{1}{k_{L,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,knudsen,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} + \frac{1}{k_{L,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} + \frac{1}{k_{L,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} + \frac{1}{k_{L,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} + \frac{1}{k_{L,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} + \frac{1}{k_{L,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} + \frac{1}{k_{L,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} + \frac{1}{k_{L,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"micropore,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k\end{aligned})"},
    {"micropore,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k\end{aligned})"},
    {"micropore,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k\end{aligned})"},
    {"micropore,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k\end{aligned})"},
    {"micropore,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k\end{aligned})"},
    {"micropore,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k\end{aligned})"},
    {"film,macropore,molecular,micropore", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,micropore", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,micropore", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,micropore", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,micropore", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,micropore", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,knudsen,micropore", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,knudsen,micropore", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,knudsen,micropore", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,knudsen,micropore", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,knudsen,micropore", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,knudsen,micropore", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,micropore", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,micropore", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,micropore", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,micropore", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,micropore", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,micropore", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,knudsen,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,knudsen,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,knudsen,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,knudsen,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,knudsen,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,knudsen,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,micropore,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,micropore,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,micropore,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,micropore,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,micropore,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,micropore,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,micropore,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,micropore,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,micropore,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,micropore,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,micropore,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,micropore,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,knudsen,micropore,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,knudsen,micropore,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,knudsen,micropore,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,knudsen,micropore,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,knudsen,micropore,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,knudsen,micropore,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,micropore,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,micropore,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,micropore,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,micropore,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,micropore,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"macropore,molecular,knudsen,micropore,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,micropore,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,micropore,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,micropore,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,micropore,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,micropore,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,micropore,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{m,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,knudsen,micropore,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,knudsen,micropore,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,knudsen,micropore,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,knudsen,micropore,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,knudsen,micropore,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,knudsen,micropore,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{K,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,micropore,lumped", "slope", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,micropore,lumped", "slope", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,micropore,lumped", "slope", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,micropore,lumped", "secant", "sphere", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,micropore,lumped", "secant", "cylinder", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_f}{2\,k_f} + \frac{K\,\tau\,r_f^{2}}{8\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
    {"film,macropore,molecular,knudsen,micropore,lumped", "secant", "slab", R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,\ell}{k_f} + \frac{K\,\tau\,\ell^{2}}{3\,\varepsilon_p\,D_{B,i}} + \frac{r_c^{2}}{15\,D_{c,i}} + \frac{1}{k_{L,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{D_h} \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}} \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ D_{c,i} &= D_{c0} \\ k_{L,i} &= k \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned})"},
  };
  return g;
}

MassTransferCoefficientSeriesResistance Model(const std::string& on, const std::string& mode) {
  MassTransferCoefficientSeriesResistance m;
  MassTransferResistances r;
  r.lumped = false;
  std::stringstream ss(on);
  for (std::string t; std::getline(ss, t, ',');) {
    if (t == "film") r.film = true;
    else if (t == "macropore") r.macropore = true;
    else if (t == "molecular") r.molecular = true;
    else if (t == "knudsen") r.knudsen = true;
    else if (t == "surface") r.surface = true;
    else if (t == "micropore") r.micropore = true;
    else if (t == "lumped") r.lumped = true;
    else ADD_FAILURE() << "unknown switch " << t;
  }
  m.resistances_ = r;
  int i = 0;
  for (const char* tag : CapacityFactorModeList) {
    if (mode == tag) m.capacity_mode_ = i;
    ++i;
  }
  return m;
}

}  // namespace

TEST(ResistanceEquation, Compose) {
  ASSERT_EQ(GoldenList().size(), 186u);
  for (const Golden& g : GoldenList()) {
    const auto m = Model(g.on, g.mode);
    const std::string name = g.shape;
    const DiffusionShape shape = name == "slab"       ? DiffusionShape::Slab
                                 : name == "cylinder" ? DiffusionShape::Cylinder
                                                      : DiffusionShape::Sphere;
    EXPECT_EQ(MassTransferEquationLatex(m, shape), g.latex) << g.on << " / " << g.mode << " / " << g.shape;
  }
}

TEST(ResistanceEquation, ActivationEnergiesShowTheArrheniusForms) {
  auto m = Model("lumped", "slope");
  m.activation_energy_ = 2e4;
  EXPECT_EQ(MassTransferEquationLatex(m, DiffusionShape::Sphere),
            R"(\begin{aligned}\frac{1}{k_i} &= \frac{1}{k_{L,i}} \\ k_{L,i} &= k_0\,e^{-E_a/RT}\end{aligned})");
  // An expression is not "the number 0": the general form.
  m.activation_energy_.SetExpr("0 * 1");
  EXPECT_NE(MassTransferEquationLatex(m, DiffusionShape::Sphere).find("e^{-E_a/RT}"), std::string::npos);

  auto c = Model("micropore", "slope");
  c.micropore_activation_energy_ = 1e4;
  EXPECT_EQ(MassTransferEquationLatex(c, DiffusionShape::Slab),
            R"(\begin{aligned}\frac{1}{k_i} &= \frac{r_c^{2}}{15\,D_{c,i}} \\ D_{c,i} &= D_{c0}\,e^{-E_{a,c}/RT}\end{aligned})");
}

TEST(ResistanceEquation, TakesTheShapeFromTheLayer) {
  const auto m = Model("film,macropore", "slope");
  MixedAdsorbentLayer layer;
  // A packed layer: its shape and its film correlation.
  EXPECT_EQ(LayerDiffusionShape(layer), DiffusionShape::Sphere);
  EXPECT_EQ(MassTransferEquationLatex(m, layer),
            MassTransferEquationLatex(m, DiffusionShape::Sphere, &layer.film_correlation_));
  layer.particle_shape_ = ParticleShape::Cylinder;
  EXPECT_EQ(LayerDiffusionShape(layer), DiffusionShape::Cylinder);
  EXPECT_EQ(MassTransferEquationLatex(m, layer),
            MassTransferEquationLatex(m, DiffusionShape::Cylinder, &layer.film_correlation_));
  // A structured layer is a slab whatever its stored particle shape.
  layer.kind_ = LayerKind::Monolith;
  EXPECT_EQ(LayerDiffusionShape(layer), DiffusionShape::Slab);
  EXPECT_EQ(MassTransferEquationLatex(m, layer), MassTransferEquationLatex(m, DiffusionShape::Slab));
}

TEST(ResistanceEquation, ShowsTheLayersFilmCorrelation) {
  const auto m = Model("film,macropore,molecular", "slope");
  MixedAdsorbentLayer layer;
  const std::string wf = MassTransferEquationLatex(m, layer);
  EXPECT_EQ(wf, R"(\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}})"
                R"( \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ Sh &= 2 + 1.1\,Sc^{1/3}\,Re^{0.6})"
                R"( \\ Re &= \frac{\rho_g\,u\,d_p}{\mu} \\ Sc &= \frac{\mu}{\rho_g\,D_{m,i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})");
  layer.film_correlation_ = FilmCorrelation::RanzMarshall;
  EXPECT_NE(MassTransferEquationLatex(m, layer).find(R"(Sh &= 2 + 0.6\,Re^{1/2}\,Sc^{1/3})"), std::string::npos);
  layer.film_correlation_ = FilmCorrelation::Gunn;
  const std::string gunn = MassTransferEquationLatex(m, layer);
  EXPECT_NE(gunn.find(R"(Sh &= \left(7 - 10\,\varepsilon_b)"), std::string::npos);
  EXPECT_NE(gunn, wf) << "the correlation changes the equation";
  // Without the film term, or in a structured layer, no correlation line.
  EXPECT_EQ(MassTransferEquationLatex(Model("macropore,molecular", "slope"), layer).find("Sh"), std::string::npos);
  layer.kind_ = LayerKind::Monolith;
  EXPECT_EQ(MassTransferEquationLatex(m, layer).find("Sh &= "), std::string::npos);
  EXPECT_EQ(FilmCorrelationLatex(FilmCorrelation::WakaoFunazkri).size(), 3u);
}

TEST(ResistanceEquation, PoreDiffusivityFollowsTheSwitches) {
  const std::string mol = MassTransferEquationLatex(Model("macropore,molecular", "slope"), DiffusionShape::Sphere);
  EXPECT_EQ(mol, R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})");
  EXPECT_EQ(MassTransferEquationLatex(Model("macropore,knudsen", "slope"), DiffusionShape::Sphere),
            R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{K,i}})"
            R"( \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})");
  EXPECT_EQ(MassTransferEquationLatex(Model("macropore,molecular,knudsen", "slope"), DiffusionShape::Sphere),
            R"(\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{B,i}})"
            R"( \\ \frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{1}{D_{m,i}})"
            R"( \\ D_{K,i} &= \tfrac{2}{3}\,r_{pore}\sqrt{\tfrac{8RT}{\pi M_i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned})");
}

TEST(ResistanceEquation, DescriptorShape) {
  const KindDescriptor& k = ResistanceKind();
  EXPECT_EQ(k.tag, "series_resistance");
  EXPECT_FALSE(k.legacy);
  ASSERT_EQ(k.resistances.size(), ResistanceTags().size());
  for (std::size_t i = 0; i < k.resistances.size(); ++i) {
    const ResistanceDescriptor& r = k.resistances[i];
    EXPECT_EQ(r.tag, ResistanceTags()[i]);
    EXPECT_FALSE(r.label.empty());
    EXPECT_FALSE(r.source.empty());
    EXPECT_EQ(r.parameters, MassTransferCoefficientSeriesResistance::ResistanceParameters(r.tag)) << r.tag;
    for (const auto& p : r.parameters) EXPECT_NE(k.Find(p), nullptr) << p;
    if (r.parent.empty())
      EXPECT_FALSE(r.sphere.term.empty() || r.slab.term.empty() || r.cylinder.term.empty()) << r.tag;
    else
      EXPECT_EQ(r.cylinder.where, r.sphere.where) << r.tag;
  }
  EXPECT_EQ(k.FindResistance("molecular")->parent, "macropore");
  EXPECT_EQ(k.FindResistance("knudsen")->parent, "macropore");
  EXPECT_EQ(k.FindResistance("surface")->parent, "macropore");
  EXPECT_TRUE(k.FindResistance("macropore")->needs_child);
  EXPECT_FALSE(k.FindResistance("film")->needs_child);
  EXPECT_TRUE(k.FindResistance("film")->scaled_by_capacity);
  EXPECT_TRUE(k.FindResistance("macropore")->scaled_by_capacity);
  EXPECT_FALSE(k.FindResistance("micropore")->scaled_by_capacity);
  ASSERT_EQ(k.capacity_modes.size(), std::size(CapacityFactorModeList));
  for (std::size_t i = 0; i < k.capacity_modes.size(); ++i) EXPECT_EQ(k.capacity_modes[i].tag, CapacityFactorModeList[i]);

  // Every former kind is legacy and a preset; the preset reproduces its
  // switches and mode.
  std::set<std::string> presets;
  for (const auto& p : k.presets) presets.insert(p.tag);
  for (std::size_t i = 0; i < static_cast<std::size_t>(MassTransferCoefficientType::SERIES_RESISTANCE); ++i) {
    const KindDescriptor* old = KindAt(ModelFamily::RateCoefficient, i);
    ASSERT_NE(old, nullptr);
    EXPECT_TRUE(old->legacy) << old->tag;
    EXPECT_EQ(presets.count(old->tag), 1u) << old->tag;
  }
  for (const auto& p : k.presets) {
    MassTransferCoefficientSeriesResistance m;
    m.resistances_ = MassTransferResistances{false, false, false, false, false, false};
    for (const auto& t : p.on) m.Switch(t) = true;
    m.capacity_mode_ = p.capacity_mode;
    for (const auto& [name, v] : p.values) {
      for (auto& [field, param] : ResistanceFields(&m))
        if (field == name) *param = v;
    }
    if (p.tag == "arrhenius") m.activation_energy_ = 1e4;
    EXPECT_EQ(m.PresetTag(), p.tag);
  }
}

