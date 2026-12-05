/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include <map>
#include <string>
#include <tuple>

#include "adsim/objects/manifests.h"
#include "adsim/objects/model_kinds.h"

namespace adsim {

  namespace {

    struct SymbolRow {
      const char* family;
      const char* kind;
      const char* parameter;
      const char* symbol;
      const char* doc;
    };

    // From the docs' symbol tables (scripts/docs/gen_parameter_symbols.py).
    constexpr SymbolRow kSymbols[] = {
#include "parameter_symbols.inc"
    };

    using Key = std::tuple<std::string, std::string, std::string>;
    const std::map<Key, const SymbolRow*>& Index() {
      static const std::map<Key, const SymbolRow*> index = [] {
        std::map<Key, const SymbolRow*> m;
        for (const auto& r : kSymbols) m.emplace(Key{r.family, r.kind, r.parameter}, &r);
        return m;
      }();
      return index;
    }

  }  // namespace

  std::string ParameterSymbol(const std::string& family, const std::string& kind, const std::string& parameter) {
    const auto it = Index().find(Key{family, kind, parameter});
    return it != Index().end() ? std::string(it->second->symbol) : std::string();
  }

  std::string KindParameterSymbol(const KindDescriptor& kind, const std::string& parameter) {
    auto within = [&](const auto& list) { return !list.empty() && &kind >= &list.front() && &kind <= &list.back(); };
    if (within(IsothermKindDescriptors())) return ParameterSymbol("isotherm", kind.tag, parameter);
    for (ModelFamily f : AllModelFamilies())
      if (within(KindDescriptors(f))) return ParameterSymbol(ModelFamilyName(f), kind.tag, parameter);
    return {};
  }

  std::vector<ParameterSymbolSource> ParameterSymbolSources() {
    std::vector<ParameterSymbolSource> out;
    for (const auto& r : kSymbols) out.push_back({r.family, r.kind, r.parameter, r.symbol, r.doc});
    return out;
  }

}  // namespace adsim
