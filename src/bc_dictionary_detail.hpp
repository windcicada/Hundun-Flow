// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace hundun::detail::boundary {
using Words = std::vector<std::string>;
using Values = std::array<float, 2>;

inline void check(bool valid, const std::string& message) {
  if (!valid) throw std::runtime_error("COAST boundary: " + message);
}

inline float number(const std::string& token) {
  std::size_t len = 0;
  const float value = std::stof(token, &len);
  check(len == token.size() && std::isfinite(value), "invalid value " + token);
  return value;
}

// Read the original patch grammar. Inlet velocity has two independent
// declarations: the vector and its optional wall-normal model.
struct Dictionary {
  std::map<std::string, Words> data;

  void put(const std::string& key, const Words& value) {
    check(data.emplace(key, value).second, "duplicate key " + key);
  }

  void read(std::istream& in, const std::string& prefix = {}, int depth = 0) {
    check(depth < 5, "invalid dictionary nesting");
    std::string key, token;
    while (in >> key) {
      if (key == "}") return;
      Words values;
      while (in >> token && token != "{" && token != ";") {
        check(token != "}", "missing semicolon after " + key);
        if (token != "(" && token != ")") values.push_back(token);
      }
      check(bool(in), "incomplete entry " + key);
      if (token == "{") {
        if (!values.empty()) put(prefix + key, values);
        read(in, prefix + key + ".", depth + 1);
      } else {
        check(!values.empty(), "empty entry " + key);
        if (key == "u" && values.front() == "model") key = "u.model";
        put(prefix + key, values);
      }
    }
    throw std::runtime_error("unterminated COAST boundary dictionary");
  }

  Words take(const std::string& key) {
    auto it = data.find(key);
    check(it != data.end(), "missing " + key);
    auto values = std::move(it->second);
    data.erase(it);
    return values;
  }
  bool has(const std::string& key) const { return data.count(key) != 0; }
  std::string word(const std::string& key) {
    const auto v = take(key);
    check(v.size() == 1, "invalid " + key);
    return v[0];
  }
  void expect(const std::string& key, const std::string& value) {
    check(word(key) == value, "unsupported " + key);
  }
  float fixed(const std::string& key) {
    const auto v = take(key);
    check(v.size() == 2 && v[0] == "fixedvalue", "expected fixedValue for " + key);
    return number(v[1]);
  }
  Values pair(const std::string& key) {
    const auto v = take(key);
    check(v.size() == 2, "invalid pair " + key);
    return {number(v[0]), number(v[1])};
  }
  float velocity() {
    const auto v = take("u");
    check(v.size() == 4 && v[0] == "fixedvalue" && number(v[1]) == 0.f &&
          number(v[3]) == 0.f, "expected y-directed fixed velocity");
    return number(v[2]);
  }
  void finish() const {
    if (!data.empty()) throw std::runtime_error("unsupported COAST boundary key " + data.begin()->first);
  }
};

inline std::istringstream tokens(const std::filesystem::path& config) {
  std::ifstream in(config);
  check(bool(in), "cannot open " + config.string());
  std::string text, line;
  while (std::getline(in, line)) {
    for (char c : line) {
      if (c == '#') break;
      if (c == '\'' || c == '"') continue;
      if (c >= 'A' && c <= 'Z') c = char(c - 'A' + 'a');
      if (c == '{' || c == '}' || c == '(' || c == ')' || c == ';') {
        text += ' '; text += c; text += ' ';
      } else text += c;
    }
    text += ' ';
  }
  check(in.eof() && !in.bad(), "cannot read " + config.string());
  return std::istringstream(text);
}

}  // namespace hundun::detail::boundary
