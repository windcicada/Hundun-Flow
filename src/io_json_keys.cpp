// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#include "io_case_json_detail.hpp"

#include <string_view>
#include <unordered_set>

namespace hundun::case_input {

bool has_duplicate_keys(yyjson_val* value, std::size_t depth) {
  if (value == nullptr || depth > kMaxJsonDepth) {
    return true;
  }
  if (yyjson_is_obj(value)) {
    std::unordered_set<std::string_view> keys;
    const std::size_t object_size = yyjson_obj_size(value);
    keys.reserve(object_size);
    std::size_t index = 0U;
    std::size_t maximum = 0U;
    yyjson_val* key = nullptr;
    yyjson_val* child = nullptr;
    yyjson_obj_foreach(value, index, maximum, key, child) {
      const char* key_text = yyjson_get_str(key);
      if (key_text == nullptr) {
        return true;
      }
      const std::string_view view{key_text, yyjson_get_len(key)};
      if (!keys.insert(view).second || has_duplicate_keys(child, depth + 1U)) {
        return true;
      }
    }
    return false;
  }
  if (yyjson_is_arr(value)) {
    std::size_t index = 0U;
    std::size_t maximum = 0U;
    yyjson_val* child = nullptr;
    yyjson_arr_foreach(value, index, maximum, child) {
      if (has_duplicate_keys(child, depth + 1U)) {
        return true;
      }
    }
  }
  return false;
}

}  // namespace hundun::case_input
