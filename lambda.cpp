/***********************************************************************************************************
* This file is part of the Pollard's Lambda distribution: (https://github.com/lucaselblanc/pollardslambda) *
* Copyright (c) 2024, 2026 Lucas Leblanc.                                                                  *
* Distributed under the MIT software license, see the accompanying.                                        *
* file COPYING or https://www.opensource.org/licenses/mit-license.php.                                     *
************************************************************************************************************/

/*******************************************
* Pollard's Lambda Algorithm for SECP256K1 *
* Written by Lucas Leblanc                 *
********************************************/

/* --- POLLARD'S LAMBDA ρλ (Gaudry-Schost / Galbraith-Ruprai) --- */

#include "secp256k1.h"

constexpr uint256_t N = { 0xBFD25E8CD0364141ULL, 0xBAAEDCE6AF48A03BULL, 0xFFFFFFFFFFFFFFFEULL, 0xFFFFFFFFFFFFFFFFULL };
constexpr uint64_t ONE_MONT[4] = { 0x00000001000003D1ULL, 0x0ULL, 0x0ULL, 0x0ULL };
constexpr uint64_t SUB2_FP[4] = { 0xFFFFFFFEFFFFFC2DULL, 0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL };

const std::string& RED = "\033[91m";
const std::string& GREEN = "\033[92m";
const std::string& BLUE = "\033[38;2;0;0;139m";
const std::string& CYAN = "\033[38;5;39m";
const std::string& DARK_PINK = "\033[38;2;140;70;140m";
const std::string& PINK = "\033[35m";
const std::string& ORANGE = "\033[38;2;255;128;0m";
const std::string& RESET = "\033[0m";
const char* BASE_58 = "123456789ABCDEFGHJKLMNPQRSTUVWXYZabcdefghijkmnopqrstuvwxyz";

unsigned long long ops, ops_ps;
long double sqrtM, kFactor;
int snaptime_sec = 20;

struct Buffers {
    uint64_t* scalarStepsG;
    uint64_t* scalarStepsH;
};

struct WalkState {
    uint256_t a, b;
    std::mt19937_64 rng;
    ECPointJacobian R;
    Buffers* buffers;
    uint32_t walk_id;
    uint64_t snapshot_steps;
    uint64_t snapshot_x[4];
};

struct MurmurHash3 {
    //MurmurHash3<Avalanche constants>
    size_t operator()(uint64_t x) const {
        x ^= x >> 33;
        x *= 0xff51afd7ed558ccdULL;
        x ^= x >> 33;
        x *= 0xc4ceb9fe1a85ec53ULL;
        x ^= x >> 33;
        return x;
    }
};

struct DPEntry {
    uint256_t a;
    uint256_t b;
    uint64_t x[4];
};

using DPTable = phmap::parallel_flat_hash_map<uint64_t, std::vector<DPEntry>, MurmurHash3, phmap::priv::hash_default_eq<uint64_t>, std::allocator<std::pair<const uint64_t, std::vector<DPEntry>>>, 8, std::mutex >;

const char SNAPOINT_CONSTANTS[8] = {'P', 'R', 'H', 'O', 'C', 'K', '1', '\0'};
const uint64_t SNAPOINT_HASH_OFFSET = 1469598103934665603ULL;
const uint64_t SNAPOINT_HASH_PRIME = 1099511628211ULL;

bool snapoint_walkers_state(
    bool save_snapoint,
    const std::string& snapoint_file,
    const std::string& target_pubkey_hex,
    int& key_range,
    int& walkers,
    int& dp_bits,
    int saved_window_size,
    uint32_t n_steps,
    std::vector<WalkState>& walkers_state,
    DPTable& dp_table,
    unsigned long long& total_iters,
    unsigned long long& total_cycles
)

{
    if (snapoint_file.empty()) return save_snapoint;
    if (snaptime_sec <= 0) return false;

    auto update_checksum = [](uint64_t& checksum, const void* data, size_t size) {
        const unsigned char* bytes = static_cast<const unsigned char*>(data);
        for (size_t i = 0; i < size; i++) {
            checksum ^= bytes[i];
            checksum *= SNAPOINT_HASH_PRIME;
        }
    };

    auto snapoint_directory = [](const std::string& file) {
        size_t slash = file.find_last_of('/');
        if (slash == std::string::npos) return std::string(".");
        if (slash == 0) return std::string("/");
        return file.substr(0, slash);
    };

    auto sync_snapoint_directory = [&](const std::string& file) {
        int directory_fd = ::open(snapoint_directory(file).c_str(), O_RDONLY | O_DIRECTORY);
        if (directory_fd < 0) return false;
        bool synced = (::fsync(directory_fd) == 0);
        ::close(directory_fd);
        return synced;
    };

    if (save_snapoint) {
        std::string temporary_file = snapoint_file + ".tmp." + std::to_string(static_cast<unsigned long long>(::getpid()));
        int snapoint_fd = ::open(temporary_file.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0600);
        if (snapoint_fd < 0) return false;

        uint64_t checksum = SNAPOINT_HASH_OFFSET;
        auto write_bytes = [&](const void* data, size_t size, bool include_in_checksum = true) {
            if (include_in_checksum) update_checksum(checksum, data, size);
            const unsigned char* bytes = static_cast<const unsigned char*>(data);
            while (size > 0) {
                ssize_t written = ::write(snapoint_fd, bytes, size);
                if (written < 0) {
                    if (errno == EINTR) continue;
                    return false;
                }
                if (written == 0) return false;
                bytes += written;
                size -= static_cast<size_t>(written);
            }
            return true;
        };

        auto write_value = [&](const auto& value) {
            return write_bytes(&value, sizeof(value));
        };

        auto write_string = [&](const std::string& value) {
            if (value.size() > std::numeric_limits<uint32_t>::max()) return false;
            uint32_t string_size = static_cast<uint32_t>(value.size());
            return write_value(string_size) && (string_size == 0 || write_bytes(value.data(), string_size));
        };

        auto write_uint256 = [&](const uint256_t& value) {
            return write_bytes(value.limbs, sizeof(value.limbs));
        };

        auto write_jacobian = [&](const ECPointJacobian& point) {
            int32_t infinity = point.infinity;
            return write_bytes(point.X, sizeof(point.X)) &&
                   write_bytes(point.Y, sizeof(point.Y)) &&
                   write_bytes(point.Z, sizeof(point.Z)) &&
                   write_value(infinity);
        };

        auto write_dp_entry = [&](const DPEntry& entry) {
            return write_uint256(entry.a) && write_uint256(entry.b) && write_value(entry.x);
        };

        uint32_t version = 1;
        int32_t saved_key_range = key_range;
        int32_t saved_walkers = walkers;
        int32_t saved_dp_bits = dp_bits;
        int32_t snapoint_window_size = saved_window_size;
        uint64_t saved_total_iters = total_iters;
        uint64_t saved_total_cycles = total_cycles;
        uint64_t walkers_count = static_cast<uint64_t>(walkers_state.size());
        uint64_t dp_bucket_count = static_cast<uint64_t>(dp_table.size());

        bool ok =
            write_bytes(SNAPOINT_CONSTANTS, sizeof(SNAPOINT_CONSTANTS)) &&
            write_value(version) &&
            write_string(target_pubkey_hex) &&
            write_value(saved_key_range) &&
            write_value(saved_walkers) &&
            write_value(saved_dp_bits) &&
            write_value(snapoint_window_size) &&
            write_value(n_steps) &&
            write_value(saved_total_iters) &&
            write_value(saved_total_cycles) &&
            write_value(walkers_count
        );

        for (size_t i = 0; ok && i < walkers_state.size(); i++) {
            WalkState& walker = walkers_state[i];
            ok =
                write_value(walker.walk_id) &&
                write_uint256(walker.a) &&
                write_uint256(walker.b) &&
                write_jacobian(walker.R) &&
                write_value(walker.snapshot_steps) &&
                write_bytes(walker.snapshot_x, sizeof(walker.snapshot_x)
            );
        }

        ok = ok && write_value(dp_bucket_count);
        for (auto it = dp_table.cbegin(); ok && it != dp_table.cend(); ++it) {
            uint64_t dp_x0 = it->first;
            uint64_t dp_count = static_cast<uint64_t>(it->second.size());
            ok = write_value(dp_x0) && write_value(dp_count);
            for (size_t i = 0; ok && i < it->second.size(); i++) {
                ok = write_dp_entry(it->second[i]);
            }
        }

        ok = ok && write_bytes(&checksum, sizeof(checksum), false);
        ok = ok && (::fsync(snapoint_fd) == 0);
        if (::close(snapoint_fd) != 0) ok = false;

        if (!ok) {
            ::unlink(temporary_file.c_str());
            return false;
        }
        if (::rename(temporary_file.c_str(), snapoint_file.c_str()) != 0) {
            ::unlink(temporary_file.c_str());
            return false;
        }
        return sync_snapoint_directory(snapoint_file);
    }

    struct stat snapoint_stat {};
    if (::stat(snapoint_file.c_str(), &snapoint_stat) != 0 || snapoint_stat.st_size < 64) return false;

    std::ifstream snapoint(snapoint_file.c_str(), std::ios::binary);
    if (!snapoint.good()) return false;

    uint64_t checksum = SNAPOINT_HASH_OFFSET;
    auto read_bytes = [&](void* data, size_t size, bool include_in_checksum = true) {
        snapoint.read(static_cast<char*>(data), size);
        if (!snapoint) return false;
        if (include_in_checksum) update_checksum(checksum, data, size);
        return true;
    };

    auto read_value = [&](auto& value) {
        return read_bytes(&value, sizeof(value));
    };

    auto read_string = [&](std::string& value, uint32_t max_size) {
        uint32_t string_size = 0;
        if (!read_value(string_size) || string_size > max_size) return false;
        value.assign(string_size, '\0');
        return string_size == 0 || read_bytes(&value[0], string_size);
    };

    auto read_uint256 = [&](uint256_t& value) {
        return read_bytes(value.limbs, sizeof(value.limbs));
    };

    auto read_jacobian = [&](ECPointJacobian& point) {
        int32_t infinity = 0;
        if (!read_bytes(point.X, sizeof(point.X)) ||
            !read_bytes(point.Y, sizeof(point.Y)) ||
            !read_bytes(point.Z, sizeof(point.Z)) ||
            !read_value(infinity)) {
            return false;
        }
        point.infinity = infinity;
        return true;
    };

    auto read_dp_entry = [&](DPEntry& entry) {
        return read_uint256(entry.a) && read_uint256(entry.b) && read_value(entry.x);
    };

    char magic[8] = {};
    uint32_t version = 0;
    std::string saved_target;
    int32_t saved_key_range = 0;
    int32_t saved_walkers = 0;
    int32_t saved_dp_bits = 0;
    int32_t snapoint_window_size = 0;
    uint32_t saved_n_steps = 0;
    uint64_t saved_total_iters = 0;
    uint64_t saved_total_cycles = 0;
    uint64_t walkers_count = 0;

    if (!read_bytes(magic, sizeof(magic)) ||
        memcmp(magic, SNAPOINT_CONSTANTS, sizeof(SNAPOINT_CONSTANTS)) != 0 ||
        !read_value(version) ||
        version != 1 ||
        !read_string(saved_target, 128) ||
        !read_value(saved_key_range) ||
        !read_value(saved_walkers) ||
        !read_value(saved_dp_bits) ||
        !read_value(snapoint_window_size) ||
        !read_value(saved_n_steps) ||
        !read_value(saved_total_iters) ||
        !read_value(saved_total_cycles) ||
        !read_value(walkers_count)) {
        return false;
    }

    if (saved_target != target_pubkey_hex) {
	return false;
    }

    std::vector<WalkState> loaded_walkers(static_cast<size_t>(walkers_count));
    for (size_t i = 0; i < loaded_walkers.size(); i++) {
        WalkState walker{};
        if (!read_value(walker.walk_id) ||
            !read_uint256(walker.a) ||
            !read_uint256(walker.b) ||
            !read_jacobian(walker.R) ||
            !read_value(walker.snapshot_steps) ||
            !read_bytes(walker.snapshot_x, sizeof(walker.snapshot_x))) {
            return false;
        }
        if (walker.walk_id != i) return false;
        walker.buffers = nullptr;
        loaded_walkers[i] = walker;
    }

    uint64_t dp_bucket_count = 0;
    if (!read_value(dp_bucket_count) || dp_bucket_count > static_cast<uint64_t>(snapoint_stat.st_size) / sizeof(uint64_t)) return false;

    DPTable loaded_dp_table;
    for (uint64_t bucket_idx = 0; bucket_idx < dp_bucket_count; bucket_idx++) {
        uint64_t dp_x0 = 0;
        uint64_t dp_count = 0;
        if (!read_value(dp_x0) || !read_value(dp_count)) return false;
        if (dp_count > static_cast<uint64_t>(snapoint_stat.st_size) / sizeof(DPEntry)) return false;

        std::vector<DPEntry> dp_entries;
        dp_entries.reserve(static_cast<size_t>(dp_count));
        for (uint64_t entry_idx = 0; entry_idx < dp_count; entry_idx++) {
            DPEntry entry;
            if (!read_dp_entry(entry)) return false;
            dp_entries.push_back(entry);
        }
        loaded_dp_table.emplace(dp_x0, std::move(dp_entries));
    }

    uint64_t expected_checksum = 0;
    char extra = 0;
    if (!read_bytes(&expected_checksum, sizeof(expected_checksum), false)) return false;
    snapoint.read(&extra, 1);
    if (!snapoint.eof() || expected_checksum != checksum) return false;

    walkers_state = std::move(loaded_walkers);
    dp_table.swap(loaded_dp_table);
    total_iters = saved_total_iters;
    total_cycles = saved_total_cycles;
    key_range = saved_key_range;
    walkers   = saved_walkers;
    dp_bits   = saved_dp_bits;
    return true;
}

void loading_bar(uint64_t current, uint64_t total, const std::string& label) {
    if (total == 0) return;
    float percent = (float)current / total;
    int barWidth = 40;
    int pos = barWidth * percent;

    std::cout << "\033[2A\r";
    std::cout << label << "\n";
    for (int i = 0; i < barWidth; ++i) {
        if (i < pos) std::cout << PINK << "█" << RESET;
        else std::cout << DARK_PINK << "▒" << RESET;
    }

    std::cout << " " << std::fixed << std::setprecision(1) << (percent * 100.0) << "%" << std::endl;
}

std::string format_number(long double n) {
    std::string s = std::to_string((unsigned long long)n);
    for (int i = (int)s.size() - 3; i > 0; i -= 3)
        s.insert(i, ".");
    return s;
}

std::string format_time(long double time)
{
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(2) << time;
    return oss.str();
}

auto cores = std::thread::hardware_concurrency();
int windowSize;

void uint256_to_uint64_array(uint64_t* out, const uint256_t& value) {
    out[0] = value.limbs[0];
    out[1] = value.limbs[1];
    out[2] = value.limbs[2];
    out[3] = value.limbs[3];
}

std::string uint256_to_hex(const uint256_t& value) {
    std::ostringstream oss;
    oss << std::hex << std::setfill('0');
    for(int i = 3; i >= 0; i--) {
        oss << std::setw(16) << value.limbs[i];
    }
    return oss.str();
}

std::string gradient_zeros(std::string hex, const std::string& color_1, const std::string& color_2) {
    size_t first_nonzero = hex.find_first_not_of('0');
    if (std::string::npos == first_nonzero) { return color_1 + hex + RESET; }
    std::string leading_zeros = hex.substr(0, first_nonzero);
    std::string value = hex.substr(first_nonzero);
    return color_1 + leading_zeros + RESET + color_2 + value + RESET;
}

static inline int hex_digit_to_val(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}

std::vector<unsigned char> hex_to_bytes(const std::string& hex) {
    if (hex.length() % 2 != 0) {
        throw std::invalid_argument("The hexadecimal string must have an even number of characters!");
    }

    std::vector<unsigned char> bytes(hex.size() / 2);
    for (size_t i = 0; i < bytes.size(); i++) {
        int hi = hex_digit_to_val(hex[2 * i]);
        int lo = hex_digit_to_val(hex[2 * i + 1]);
        if (hi < 0 || lo < 0) {
            throw std::invalid_argument("Invalid hexadecimal character encountered!");
        }
        bytes[i] = static_cast<unsigned char>((hi << 4) | lo);
    }
    return bytes;
}

void getfcw(int key_range) {
    int w = 6;

    const long double exp_steps = sqrtl(2.0L * logl(2.0L)) * std::pow(2.0L, (key_range - 1) / 2.0L);
    size_t pointSize = sizeof(ECPointJacobian);
    double ideal_memory = exp_steps * pointSize;

    size_t l1Size = 0;
    size_t l2Size = 0;
    size_t l3Size = 0;

    for (int idx = 0;; idx++) {
        std::ifstream levelFile("/sys/devices/system/cpu/cpu0/cache/index" + std::to_string(idx) + "/level");
        if (!levelFile.is_open()) break;
        int L;
        levelFile >> L;

        std::ifstream typeFile("/sys/devices/system/cpu/cpu0/cache/index" + std::to_string(idx) + "/type");
        std::string type;
        typeFile >> type;

        if (type != "Data" && type != "Unified") continue;

        std::ifstream sizeFile("/sys/devices/system/cpu/cpu0/cache/index" + std::to_string(idx) + "/size");
        std::string sizeStr;
        sizeFile >> sizeStr;
        if (sizeStr.empty()) continue;

        size_t mult = 1;
        char suffix = sizeStr.back();
        bool has_suffix = false;

        if (suffix == 'K' || suffix == 'k') { mult = 1024; has_suffix = true; }
        else if (suffix == 'M' || suffix == 'm') { mult = 1024 * 1024; has_suffix = true; }
        else if (suffix == 'G' || suffix == 'g') { mult = 1024 * 1024 * 1024; has_suffix = true; }

        try {
            std::string numberStr = has_suffix ? sizeStr.substr(0, sizeStr.size() - 1) : sizeStr;
            size_t size = std::stoul(numberStr) * mult;

            if (L == 1 && type == "Data") l1Size = size;
            else if (L == 2) l2Size = size;
            else if (L == 3) l3Size = size;
        }
        catch(const std::invalid_argument& e) {
            std::cout << ORANGE << "WRNG (sysfs): " << e.what() << RESET << std::endl;
            continue;
        }
        catch(const std::out_of_range& e) {
            std::cout << ORANGE << "WRNG (sysfs): " << e.what() << RESET << std::endl;
            continue;
        }
    }

    size_t lSize = 0;

    if (l1Size > 0 && ideal_memory <= l1Size) {
        lSize = l1Size;
    }
    else if (l2Size > 0 && ideal_memory <= l2Size) {
        lSize = l2Size;
    }
    else if (l3Size > 0 && ideal_memory <= l3Size) {
        lSize = l3Size;
    }
    else {
        if (l3Size > 0) lSize = l3Size;
        else if (l2Size > 0) lSize = l2Size;
        else if (l1Size > 0) lSize = l1Size;
    }

    if (lSize == 0) {
        l1Size = 32768;   // 32 KB
        l2Size = 524288;  // 512 KB
        l3Size = 4194304; // 4 MB

        if (ideal_memory <= l1Size) lSize = l1Size;
        else if (ideal_memory <= l2Size) lSize = l2Size;
        else if (ideal_memory <= l3Size) lSize = l3Size;
        else lSize = l3Size;
    }

    if (lSize > 0) {
        size_t maxPoints = lSize / pointSize;

        if (maxPoints > 4) {
            w = static_cast<int>(std::floor(std::log2(maxPoints / 4.0)));
        }
    }

    windowSize = w;
}

void initScalarSteps(uint64_t* steps, int windowSize) {
    int tableSize = (1 << windowSize) - 1;
    for (int i = 1; i <= tableSize; i++) {
        uint256_t val = { (uint64_t)i, 0, 0, 0 };
        int idx = i - 1;
        for(int k=0; k<4; k++) {
            steps[idx * 4 + k] = val.limbs[k];
        }
    }
}

void init_secp256k1(int key_range) {
    getfcw(key_range);

    preCompG = new ECPointJacobian[1ULL << windowSize];
    preCompGphi = new ECPointJacobian[1ULL << windowSize];
    preCompH = new ECPointJacobian[1ULL << windowSize]; //internal use in secp256k1.h
    preCompHphi = new ECPointJacobian[1ULL << windowSize]; //internal use in secp256k1.h
    jacNorm = new ECPointJacobian[windowSize]; //internal use in secp256k1.h
    jacNormH = new ECPointJacobian[windowSize]; //internal use in secp256k1.h
    jacEndo = new ECPointJacobian[windowSize]; //internal use in secp256k1.h
    jacEndoH = new ECPointJacobian[windowSize]; //internal use in secp256k1.h

    initPreCompG(windowSize);
}

uint256_t mod_add_N(const uint256_t& a, const uint256_t& b) {
    uint256_t res{};
    uint64_t carry = 0;

    for (int i = 0; i < 4; ++i) {
        const uint64_t ai = a.limbs[i];
        const uint64_t bi = b.limbs[i];
        const uint64_t s1 = ai + bi;
        const uint64_t c1 = (s1 < ai);
        const uint64_t s2 = s1 + carry;
        const uint64_t c2 = (s2 < s1);
        res.limbs[i] = s2;
        carry = c1 | c2;
    }

    bool ge = true;

    for (int i = 3; i >= 0; --i) {
        if (res.limbs[i] > N.limbs[i]) {
            break;
        }

        if (res.limbs[i] < N.limbs[i]) {
            ge = false;
            break;
        }
    }

    if (carry || ge) {
        uint64_t borrow = 0;

        for (int i = 0; i < 4; ++i) {
            const uint64_t ni = N.limbs[i];
            const uint64_t d1 = res.limbs[i] - ni;
            const uint64_t b1 = (res.limbs[i] < ni);
            const uint64_t d2 = d1 - borrow;
            const uint64_t b2 = (d1 < borrow);
            res.limbs[i] = d2;
            borrow = b1 | b2;
        }
    }

    return res;
}

uint256_t add_uint256(const uint256_t& a, const uint256_t& b) {
    uint256_t result{};
    uint64_t carry = 0;
    for(int i = 0; i < 4; i++) {
        uint64_t sum = a.limbs[i] + b.limbs[i] + carry;
        if (carry) carry = (sum <= a.limbs[i]);
        else carry = (sum < a.limbs[i]);
        result.limbs[i] = sum;
    }
    return result;
}

uint256_t sub_uint256(const uint256_t& a, const uint256_t& b) {
    uint256_t result{};
    uint64_t borrow = 0;
    for (int i = 0; i < 4; i++) {
        uint64_t ai = a.limbs[i];
        uint64_t bi = b.limbs[i];
        uint64_t res = ai - bi - borrow;
        if (borrow) borrow = (ai <= bi);
        else borrow = (ai < bi);
        result.limbs[i] = res;
    }
    return result;
}

int compare_uint256(const uint256_t& a, const uint256_t& b) {
    for (int i = 3; i >= 0; i--) {
        if (a.limbs[i] > b.limbs[i]) return 1;
        if (a.limbs[i] < b.limbs[i]) return -1;
    }
    return 0;
}

uint256_t rng_mersenne_twister(const uint256_t& min_scalar, const uint256_t& max_scalar, std::mt19937_64& rng) {
    uint256_t r{};
    uint256_t range = sub_uint256(max_scalar, min_scalar);
    uint256_t one = {1, 0, 0, 0};
    range = add_uint256(range, one);

    int actual_bit_len = 0;
    for (int i = 3; i >= 0; i--) {
        if (range.limbs[i] != 0) {
            uint64_t v = range.limbs[i];
            int b = 0;
            while (v) { b++; v >>= 1; }
            actual_bit_len = i * 64 + b;
            break;
        }
    }

    if (actual_bit_len == 0) return min_scalar;

    int max_limb_idx = (actual_bit_len - 1) / 64;
    int bits_in_last_limb = actual_bit_len % 64;

    do {
        for (int i = 0; i < 4; i++) r.limbs[i] = rng();
        for (int i = max_limb_idx + 1; i < 4; i++) r.limbs[i] = 0;
        if (bits_in_last_limb > 0) {
            r.limbs[max_limb_idx] &= (1ULL << bits_in_last_limb) - 1;
        }
    } while (compare_uint256(r, range) >= 0);

    return add_uint256(r, min_scalar);
}

static inline void fast_scalar_add(uint64_t* r, const uint64_t* a, const uint64_t* b) {
    uint64_t sum[4];
    unsigned char c = 0;
    c = _addcarry_u64(c, a[0], b[0], &sum[0]);
    c = _addcarry_u64(c, a[1], b[1], &sum[1]);
    c = _addcarry_u64(c, a[2], b[2], &sum[2]);
    c = _addcarry_u64(c, a[3], b[3], &sum[3]);

    uint64_t diff[4];
    unsigned char borrow = 0;
    borrow = _subborrow_u64(borrow, sum[0], 0xBFD25E8CD0364141ULL, &diff[0]);
    borrow = _subborrow_u64(borrow, sum[1], 0xBAAEDCE6AF48A03BULL, &diff[1]);
    borrow = _subborrow_u64(borrow, sum[2], 0xFFFFFFFFFFFFFFFEULL, &diff[2]);
    borrow = _subborrow_u64(borrow, sum[3], 0xFFFFFFFFFFFFFFFFULL, &diff[3]);

    if (c || borrow == 0) {
        r[0] = diff[0]; r[1] = diff[1]; r[2] = diff[2]; r[3] = diff[3];
    } else {
        r[0] = sum[0]; r[1] = sum[1]; r[2] = sum[2]; r[3] = sum[3];
    }
}

static inline void fast_scalar_sub(uint64_t* r, const uint64_t* a, const uint64_t* b) {
    uint64_t diff[4];
    unsigned char borrow = 0;
    borrow = _subborrow_u64(borrow, a[0], b[0], &diff[0]);
    borrow = _subborrow_u64(borrow, a[1], b[1], &diff[1]);
    borrow = _subborrow_u64(borrow, a[2], b[2], &diff[2]);
    borrow = _subborrow_u64(borrow, a[3], b[3], &diff[3]);

    if (borrow) {
        unsigned char c = 0;
        c = _addcarry_u64(c, diff[0], 0xBFD25E8CD0364141ULL, &r[0]);
        c = _addcarry_u64(c, diff[1], 0xBAAEDCE6AF48A03BULL, &r[1]);
        c = _addcarry_u64(c, diff[2], 0xFFFFFFFFFFFFFFFEULL, &r[2]);
        c = _addcarry_u64(c, diff[3], 0xFFFFFFFFFFFFFFFFULL, &r[3]);
    } else {
        r[0] = diff[0]; r[1] = diff[1]; r[2] = diff[2]; r[3] = diff[3];
    }
}

static inline uint32_t get_step_idx(const uint64_t* x, uint32_t N_STEPS) {
    uint64_t combined = x[0] ^ (x[1] << 1) ^ (x[2] << 2) ^ (x[3] << 3);
    MurmurHash3 hasher;
    return static_cast<uint32_t>(hasher(combined) & (N_STEPS - 1));
}

bool DP(const uint64_t* affine_x, int DP_BITS) {
    if (DP_BITS <= 0) return false;
    if (DP_BITS >= 64) return (affine_x[0] == 0);
    return (affine_x[0] & ((1ULL << DP_BITS) - 1)) == 0;
}

void batchJacobianToAffine(ECPointAffine* aff_out, const ECPointJacobian* jac_in, int count, uint64_t* scratch_prefix, uint64_t* scratch_inv) {
    if (count <= 0) return;
    if (jacobianIsInfinity(&jac_in[0])) {
        memcpy(&scratch_prefix[0], ONE_MONT, 32);
    } else {
        memcpy(&scratch_prefix[0], jac_in[0].Z, 32);
    }

    for (int i = 1; i < count; i++) {
        if (jacobianIsInfinity(&jac_in[i])) {
            memcpy(&scratch_prefix[i * 4], &scratch_prefix[(i - 1) * 4], 32);
        } else {
            modMulMontP(&scratch_prefix[i * 4], &scratch_prefix[(i - 1) * 4], jac_in[i].Z);
        }
    }

    uint64_t total_inv[4];
    modExpMontP(total_inv, &scratch_prefix[(count - 1) * 4], SUB2_FP);
    uint64_t current_inv[4];
    memcpy(current_inv, total_inv, 32);

    for (int i = count - 1; i > 0; i--) {
        if (jacobianIsInfinity(&jac_in[i])) {
            continue;
        }
        modMulMontP(&scratch_inv[i * 4], current_inv, &scratch_prefix[(i - 1) * 4]);
        modMulMontP(current_inv, current_inv, jac_in[i].Z);
    }

    if (!jacobianIsInfinity(&jac_in[0])) {
        memcpy(&scratch_inv[0], current_inv, 32);
    }

    for (int i = 0; i < count; i++) {
        if (jacobianIsInfinity(&jac_in[i])) {
            aff_out[i].infinity = 1;
            memset(aff_out[i].x, 0, 32);
            memset(aff_out[i].y, 0, 32);
            continue;
        }

        uint64_t* z_inv = &scratch_inv[i * 4];
        uint64_t z2[4], z3[4], tmp_mont[4];

        modSqrMontP(z2, z_inv);
        modMulMontP(tmp_mont, jac_in[i].X, z2);
        fromMontgomeryP(aff_out[i].x, tmp_mont);

        modMulMontP(z3, z2, z_inv);
        modMulMontP(tmp_mont, jac_in[i].Y, z3);
        fromMontgomeryP(aff_out[i].y, tmp_mont);

        aff_out[i].infinity = 0;
    }
}

uint256_t lambda(std::string target_pubkey_hex, int key_range, int WALKERS, int DP_BITS, const std::string& snapoint_path, int snaptime_sec) {
    if (WALKERS < 2048 || key_range < 2 || key_range > 256) {
        std::cerr << RED << "[ERROR] Invalid parameters passed to lambda()." << RESET << std::endl;
        return {};
    }

    std::atomic<bool> search_in_progress(true);
    std::atomic<int> solved_collision_type{0};
    std::atomic<unsigned long long> total_iters{0};
    std::atomic<unsigned long long> total_cycles{0};
    std::atomic<unsigned long long> total_escapes{0};
    auto start_time = std::chrono::system_clock::now();
    auto start_time_t = std::chrono::system_clock::to_time_t(start_time);
    std::tm start_tm{};
    localtime_r(&start_time_t, &start_tm);

    uint256_t k{};
    uint256_t min_scalar{}, max_scalar{};
    {
        int limb = (key_range - 1) / 64;
        int bit = (key_range - 1) % 64;
        min_scalar.limbs[limb] = 1ULL << bit;
        for (int i = 0; i < limb; i++) max_scalar.limbs[i] = ~0ULL;
        max_scalar.limbs[limb] = (bit == 63) ? ~0ULL : (1ULL << (bit + 1)) - 1;
    }

    uint256_t half_range{};
    int hr_bit = key_range - 2;
    if (hr_bit >= 0) {
        half_range.limbs[hr_bit / 64] = 1ULL << (hr_bit % 64);
    } else {
        half_range.limbs[0] = 1;
    }
    uint256_t shift_scalar = add_uint256(min_scalar, half_range);

    auto target_pubkey = hex_to_bytes(target_pubkey_hex);
    ECPointAffine target_affine{};
    ECPointJacobian target_affine_jac{};
    if (!decompressAndValidatePublicKey(&target_affine, target_pubkey.data())) {
        std::cerr << RED << "[ERROR] Target public key is not on secp256k1 curve." << RESET << std::endl;
        return {};
    }

    affineToJacobian(&target_affine_jac, &target_affine);
    uint64_t shift_arr[4];
    uint256_to_uint64_array(shift_arr, shift_scalar);
    ECPointJacobian shift_jac;
    jacobianScalarMultPhi(&shift_jac, preCompG, preCompGphi, shift_arr, windowSize);
    uint64_t zero[4] = {0,0,0,0};
    modSubP(shift_jac.Y, zero, shift_jac.Y);
    pointAddJacobian(&target_affine_jac, &target_affine_jac, &shift_jac);
    initPreCompH(&target_affine_jac, windowSize);

    const uint32_t N_STEPS = 2048;
    const uint64_t base_rng_seed = static_cast<uint64_t>(std::random_device{}()) ^ static_cast<uint64_t>(std::chrono::high_resolution_clock::now().time_since_epoch().count());

    DPTable dp_table;
    std::vector<uint8_t> rng_seeded(WALKERS, 0);
    std::vector<WalkState> walkers_state(WALKERS);
    std::vector<uint64_t> sharedScalarStepsG((1ULL << windowSize) * 4);
    std::vector<uint64_t> sharedScalarStepsH((1ULL << windowSize) * 4);
    initScalarSteps(sharedScalarStepsG.data(), windowSize);
    initScalarSteps(sharedScalarStepsH.data(), windowSize);

    unsigned long long restored_iters = 0;
    unsigned long long restored_cycles = 0;
    int dyn_key_range = key_range;
    int dyn_walkers = WALKERS;
    int dyn_dp_bits = DP_BITS;

    bool resumed_snapoint = snapoint_walkers_state(false, snapoint_path, target_pubkey_hex, dyn_key_range, dyn_walkers, dyn_dp_bits, windowSize, N_STEPS, walkers_state, dp_table, restored_iters, restored_cycles);

    if (resumed_snapoint) {
        if(WALKERS != dyn_walkers){
            std::cout << ORANGE << "[WRNG] The number of walkers has been overwritten by the file configuration: " << RESET << CYAN << target_pubkey_hex << ".saved\n"  << RESET;
        }

        if(DP_BITS != dyn_dp_bits){
            std::cout << ORANGE << "[WRNG] The number of DP's has been overwritten by the file configuration: " << RESET << CYAN << target_pubkey_hex << ".saved\n\n"  << RESET;
        }

        key_range = dyn_key_range;
        WALKERS = dyn_walkers;
        DP_BITS = dyn_dp_bits;

        total_iters.store(restored_iters, std::memory_order_relaxed);
        total_cycles.store(restored_cycles, std::memory_order_relaxed);
    }

    const uint64_t max_trail_steps = (DP_BITS <= 0) ? 20ULL : ((DP_BITS >= 58) ? 0x0000FFFFFFFFFFFFULL : (20ULL << DP_BITS));

    struct StepLocal {
        ECPointJacobian point;
        uint256_t a;
        uint256_t b;
        uint64_t x_mont[4];
        uint64_t y_mont[4];
        uint64_t neg_y_mont[4];
    };
    std::vector<StepLocal> localStepTable(N_STEPS);
    std::mt19937_64 salt(target_affine.x[0]);

    uint256_t stepSize = {};
    int32_t ALPHA_SHIFT = 4; //𝛼 = 0.0625
    const int wild_half_bits = (key_range - 2) - ALPHA_SHIFT; // (𝛼 / 2) * N
    //const int wild_half_bits = key_range - 3; // N/4 = 2^(key_range - 3) G.Ruprai
    const int sqrt_theta_bits = DP_BITS >> 1; // exp sqrt(theta) = 2^(-DP_BITS/2)
    const int margin_shift = 3;               // ~0.72% to ~1.02% of N

    if ((key_range - 1) - ALPHA_SHIFT < (DP_BITS + 2)) {
        ALPHA_SHIFT = std::max(0, (key_range - 1) - (DP_BITS + 2));
    }

    int step_bit = wild_half_bits - sqrt_theta_bits - margin_shift;
    if (step_bit < 1) step_bit = 1;
    if (step_bit > 255) step_bit = 255;
    stepSize.limbs[step_bit >> 6] = 1ULL << (step_bit & 63);

    struct alignas(64) StepEntry {
        uint64_t x[4];
        uint64_t a[4];
        uint64_t neg_a[4];
        uint64_t y[4];
        uint64_t neg_y[4];
        uint64_t pad[4];
    };
    std::vector<StepEntry> step_table(N_STEPS);

    for (int i = 0; i < N_STEPS; i++) {
        localStepTable[i].a = uint256_t{};
        localStepTable[i].b = uint256_t{};
        localStepTable[i].a = rng_mersenne_twister(uint256_t{1}, stepSize, salt);
        uint64_t a_tmp[4];
        uint256_to_uint64_array(a_tmp, localStepTable[i].a);
        jacobianScalarMultPhi(&localStepTable[i].point, preCompG, preCompGphi, a_tmp, windowSize);
        ECPointAffine aff_step;
        jacobianToAffine(&aff_step, &localStepTable[i].point);
        affineToJacobian(&localStepTable[i].point, &aff_step);
        memcpy(localStepTable[i].x_mont, aff_step.x, 32);
        memcpy(localStepTable[i].y_mont, aff_step.y, 32);
        modSubP(localStepTable[i].neg_y_mont, zero, localStepTable[i].y_mont);
        memcpy(step_table[i].x, aff_step.x, 32);
        memcpy(step_table[i].y, aff_step.y, 32);
        modSubP(step_table[i].neg_y, zero, aff_step.y);
        memcpy(step_table[i].a, localStepTable[i].a.limbs, 32);
        scalarNeg(step_table[i].neg_a, localStepTable[i].a.limbs);
    }

    uint256_t gk{};
    int g_bit = key_range - 2; /// N÷2 G.Ruprai
    if (g_bit >= 0 && g_bit < 256) {
        gk.limbs[g_bit / 64] = 1ULL << (g_bit % 64);
    } else {
        gk.limbs[0] = 1;
    }

    uint256_t hk{};
    //int h_bit = key_range - 2; /// N÷2 G.Ruprai
    int h_bit = (key_range - 1) - ALPHA_SHIFT; /// (hk = alpha * N) Y. Zhu et al

    if (h_bit >= 0 && h_bit < 256) {
        hk.limbs[h_bit / 64] = 1ULL << (h_bit % 64);
    } else {
        hk.limbs[0] = 1;
    }

    uint256_t qk{};
    //int q_bit = key_range - 3; /// N÷4 G.Ruprai
    int q_bit = (key_range - 2) - ALPHA_SHIFT; /// (qk = (alpha / 2) * N) Y. Zhu et al

    if (q_bit >= 0 && q_bit < 256) {
        qk.limbs[q_bit / 64] = 1ULL << (q_bit % 64);
    } else {
        qk.limbs[0] = 1;
    }

    uint256_t start_margin{};
    const long double factor = std::sqrt(2.0L / (3.0L * std::acos(-1.0L))) * ((DP_BITS & 1) ? std::sqrt(2.0L) : 1.0L);
    int exp_bits = (step_bit - 1) + sqrt_theta_bits;

    if (exp_bits >= 1 && exp_bits <= (key_range - 4) && exp_bits <= 256) {
        int top_bits = (exp_bits > 64) ? 64 : exp_bits;
        uint64_t sig = static_cast<uint64_t>(std::ldexp(factor, top_bits));
        int bit_offset = exp_bits - top_bits;
        int limb_idx = bit_offset / 64, bit_in_limb = bit_offset % 64;
        if (limb_idx < 4) start_margin.limbs[limb_idx] |= (sig << bit_in_limb);
        if (bit_in_limb != 0 && limb_idx + 1 < 4) start_margin.limbs[limb_idx + 1] |= (sig >> (64 - bit_in_limb));
    }

    uint256_t gk_start_max = (compare_uint256(gk, start_margin) > 0) ? sub_uint256(gk, start_margin) : gk;
    uint256_t hk_start_min = (compare_uint256(hk, start_margin) > 0) ? add_uint256(uint256_t{1, 0, 0, 0}, start_margin) : uint256_t{1, 0, 0, 0};
    uint256_t hk_start_max = (compare_uint256(hk, start_margin) > 0) ? sub_uint256(hk, start_margin) : hk;
    if (compare_uint256(hk_start_min, hk_start_max) >= 0) {
        hk_start_min = uint256_t{1, 0, 0, 0};
        hk_start_max = hk;
    }

    auto reset = [&](WalkState* w, bool a) {
        if (__builtin_expect(!rng_seeded[w->walk_id], 0)) {
            auto splitmix64 = [](uint64_t x) -> uint64_t {
                x += 0x9e3779b97f4a7c15ULL;
                x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
                x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
                return x ^ (x >> 31);
            };
            uint64_t s0 = splitmix64(base_rng_seed ^ static_cast<uint64_t>(w->walk_id));
            uint64_t s1 = splitmix64(s0);
            uint64_t s2 = splitmix64(s1);
            uint64_t s3 = splitmix64(s2);
            std::seed_seq seq{
                static_cast<uint32_t>(s0), static_cast<uint32_t>(s0 >> 32),
                static_cast<uint32_t>(s1), static_cast<uint32_t>(s1 >> 32),
                static_cast<uint32_t>(s2), static_cast<uint32_t>(s2 >> 32),
                static_cast<uint32_t>(s3), static_cast<uint32_t>(s3 >> 32)
            };
            w->rng.seed(seq);
            rng_seeded[w->walk_id] = 1;
        }

        bool is_neg = false;
        uint64_t a_arr[4];

        if (a) {
            w->a = rng_mersenne_twister(uint256_t{1}, gk_start_max, w->rng);
            w->b = uint256_t{};
            uint256_to_uint64_array(a_arr, w->a);
        } else {
            uint256_t raw_a = rng_mersenne_twister(hk_start_min, hk_start_max, w->rng);
            if (compare_uint256(raw_a, qk) == 0) {
                raw_a = add_uint256(raw_a, uint256_t{1, 0, 0, 0});
            }

            if (compare_uint256(raw_a, qk) < 0) {
                is_neg = true;
                uint256_t diff = sub_uint256(qk, raw_a);
                uint256_to_uint64_array(a_arr, diff);
            } else {
                uint256_t diff = sub_uint256(raw_a, qk);
                uint256_to_uint64_array(a_arr, diff);
            }
            scalarSub(w->a.limbs, raw_a.limbs, qk.limbs);
            w->b = uint256_t{};
            w->b.limbs[0] = 1;
        }

        w->snapshot_steps = 0;
        memset(w->snapshot_x, 0, 32);

        ECPointJacobian Ra;
        jacobianScalarMultPhi(&Ra, preCompG, preCompGphi, a_arr, windowSize);
        if (is_neg) {
            uint64_t zero_l[4] = {0, 0, 0, 0};
            modSubP(Ra.Y, zero_l, Ra.Y);
        }

        if (a) {
            w->R = Ra;
        } else {
            pointAddJacobian(&w->R, &Ra, &target_affine_jac);
        }
    };

    auto out_of_bounds = [&](const uint64_t* a_limbs, const uint256_t& max_bound) -> bool {
        uint256_t a_val;
        memcpy(a_val.limbs, a_limbs, 32);
        if (a_val.limbs[3] > 0x7FFFFFFFFFFFFFFFULL) {
            a_val = sub_uint256(N, a_val);
        }
        return compare_uint256(a_val, max_bound) > 0;
    };

    std::cout << CYAN << "Started at: " << RESET << PINK << std::put_time(&start_tm, "%H:%M:%S") << RESET << std::endl;
    std::cout << CYAN << "Threads: " << RESET << PINK << cores << RESET << std::endl;
    std::cout << CYAN << "Walkers: " << RESET << PINK << WALKERS << RESET << std::endl;
    std::cout << CYAN << "DP Bits: " << RESET << PINK << DP_BITS << RESET << std::endl;
    std::cout << CYAN << "Key Range: " << RESET << PINK << (key_range) << RESET << std::endl;
    std::cout << CYAN << "Min Range: " << RESET << gradient_zeros(uint256_to_hex(min_scalar), DARK_PINK, PINK) << std::endl;
    std::cout << CYAN << "Max Range: " << RESET << gradient_zeros(uint256_to_hex(max_scalar), DARK_PINK, PINK) << std::endl;
    std::cout << BLUE << "---------------------------------------------------------------------------" << RESET;
    std::cout << "\n\n\n\n\n\n\n";

    if (!resumed_snapoint)
    {
        unsigned int load_threads = std::min<unsigned int>(cores, WALKERS);
        std::vector<std::thread> load_workers;
        load_workers.reserve(load_threads);
        std::atomic<int> loaded_count{0};

        auto load_worker = [&](int start, int end)
        {
            for (int i = start; i < end; i++)
            {
                walkers_state[i].walk_id = i;
                walkers_state[i].buffers = nullptr;
                reset(&walkers_state[i], i % 2 == 0);
            }
        };

        int chunk = WALKERS / load_threads;
        for (unsigned int t = 0; t < load_threads; t++)
        {
            int start = t * chunk;
            int end = (t == load_threads - 1) ? WALKERS : start + chunk;
            load_workers.emplace_back(load_worker, start, end);
        }

        for (auto& th : load_workers)
        {
            if (th.joinable()) { th.join(); }
        }
    }

    for (auto& walker : walkers_state) {
        if (walker.buffers == nullptr) walker.buffers = new Buffers();
        walker.buffers->scalarStepsG = sharedScalarStepsG.data();
        walker.buffers->scalarStepsH = sharedScalarStepsH.data();
    }

    std::atomic<unsigned long long> snapoint_saves{0};
    std::atomic<unsigned long long> snapoint_errors{0};
    if (!resumed_snapoint && !snapoint_path.empty() && snaptime_sec > 0) {
        unsigned long long saved_iters = total_iters.load(std::memory_order_relaxed);
        unsigned long long saved_cycles = total_cycles.load(std::memory_order_relaxed);
        bool saved = snapoint_walkers_state(true, snapoint_path, target_pubkey_hex, key_range, WALKERS, DP_BITS, windowSize, N_STEPS, walkers_state, dp_table, saved_iters, saved_cycles);
        if (saved) snapoint_saves.fetch_add(1, std::memory_order_relaxed);
        else snapoint_errors.fetch_add(1, std::memory_order_relaxed);
    }

    auto last_print = std::chrono::steady_clock::now();
    std::mutex snapoint_mutex;
    std::condition_variable snapoint_cv;
    bool snapoint_requested = false;
    unsigned int snapoint_paused = 0;
    unsigned int snapoint_thread_count = 0;

    auto snapoint_pause = [&](auto sync_fn) {
        if (snapoint_path.empty() || snaptime_sec <= 0) return;
        std::unique_lock<std::mutex> lock(snapoint_mutex);
        if (!snapoint_requested) return;
        sync_fn();
        snapoint_paused++;
        snapoint_cv.notify_all();
        snapoint_cv.wait(lock, [&]() {
            return !snapoint_requested || !search_in_progress.load(std::memory_order_acquire);
        });
        snapoint_paused--;
        snapoint_cv.notify_all();
    };

    auto save_coordinated_snapoint = [&]() {
        if (snapoint_path.empty() || snaptime_sec <= 0 || snapoint_thread_count == 0) return false;
        {
            std::unique_lock<std::mutex> lock(snapoint_mutex);
            snapoint_requested = true;
            snapoint_cv.notify_all();
            snapoint_cv.wait(lock, [&]() {
                return snapoint_paused >= snapoint_thread_count || !search_in_progress.load(std::memory_order_acquire);
            });

            if (!search_in_progress.load(std::memory_order_acquire)) {
                snapoint_requested = false;
                lock.unlock();
                snapoint_cv.notify_all();
                return false;
            }
        }

        unsigned long long saved_iters = total_iters.load(std::memory_order_relaxed);
        unsigned long long saved_cycles = total_cycles.load(std::memory_order_relaxed);
        bool ok = snapoint_walkers_state(true, snapoint_path, target_pubkey_hex, key_range, WALKERS, DP_BITS, windowSize, N_STEPS, walkers_state, dp_table, saved_iters, saved_cycles);

        if(snaptime_sec > 0){
            if (ok) snapoint_saves.fetch_add(1, std::memory_order_relaxed);
            else snapoint_errors.fetch_add(1, std::memory_order_relaxed);
        }

        {
            if(snaptime_sec <= 0) return false;
            std::unique_lock<std::mutex> lock(snapoint_mutex);
            snapoint_requested = false;
            lock.unlock();
            snapoint_cv.notify_all();
            lock.lock();
            snapoint_cv.wait(lock, [&]() { return snapoint_paused == 0; });
        }
        snapoint_cv.notify_all();
        return ok;
    };

    auto worker = [&](int id_start, int id_end) {
        try {
            int local_count = id_end - id_start;
            std::vector<ECPointJacobian> jac_batch(local_count);
            std::vector<ECPointAffine> aff_batch(local_count);
            std::vector<uint64_t> scratch_prefix(local_count * 4);
            std::vector<uint64_t> X_m(local_count * 4);
            std::vector<uint64_t> Y_m(local_count * 4);
            std::vector<uint64_t> A_m(local_count * 4);
            std::vector<uint64_t> dx(local_count * 4);
            std::vector<uint32_t> cur_step_idx(local_count);
            constexpr uint32_t INV_FLAG = 0x80000000u;
            std::vector<uint32_t> last_jmp_id(local_count, 0xFFFFFFFFu);
            std::vector<uint64_t> snap_x(local_count * 4);
            std::vector<uint64_t> snap_steps(local_count, 0);
            uint64_t local_iters_accum = 0;

            for (int i = 0; i < local_count; i++) {
                jac_batch[i] = walkers_state[id_start + i].R;
                memcpy(&A_m[i * 4], walkers_state[id_start + i].a.limbs, 32);
            }

            batchJacobianToAffine(aff_batch.data(), jac_batch.data(), local_count, scratch_prefix.data(), dx.data());

            for (int i = 0; i < local_count; i++) {
                memcpy(&X_m[i * 4], aff_batch[i].x, 32);
                memcpy(&Y_m[i * 4], aff_batch[i].y, 32);
                const WalkState& ws = walkers_state[id_start + i];
                if (ws.snapshot_steps > 0 &&
                    (ws.snapshot_x[0] != 0 || ws.snapshot_x[1] != 0 ||
                     ws.snapshot_x[2] != 0 || ws.snapshot_x[3] != 0)) {
                    memcpy(&snap_x[i * 4], ws.snapshot_x, 32);
                    snap_steps[i] = ws.snapshot_steps;
                } else {
                    memcpy(&snap_x[i * 4], &X_m[i * 4], 32);
                    snap_steps[i] = 0;
                }
                uint32_t step_idx = get_step_idx(&X_m[i * 4], N_STEPS);
                bool negate = Y_m[i * 4] & 1;
                cur_step_idx[i] = step_idx | (negate ? INV_FLAG : 0);
            }

            auto sync_jac = [&]() {
                for (int i = 0; i < local_count; i++) {
                    ECPointAffine aff;
                    memcpy(aff.x, &X_m[i * 4], 32);
                    memcpy(aff.y, &Y_m[i * 4], 32);
                    aff.infinity = 0;
                    affineToJacobian(&walkers_state[id_start + i].R, &aff);
                    memcpy(walkers_state[id_start + i].a.limbs, &A_m[i * 4], 32);
                    memcpy(walkers_state[id_start + i].snapshot_x, &snap_x[i * 4], 32);
                    walkers_state[id_start + i].snapshot_steps = snap_steps[i];
                }
            };

            auto restart_walker_in_batch = [&](int i) {
                WalkState* w = &walkers_state[id_start + i];
                bool is_tame = (w->walk_id % 2 == 0);
                reset(w, is_tame);
                ECPointAffine aff;
                jacobianToAffine(&aff, &w->R);
                memcpy(&X_m[i * 4], aff.x, 32);
                memcpy(&Y_m[i * 4], aff.y, 32);
                memcpy(&A_m[i * 4], w->a.limbs, 32);
                memcpy(&snap_x[i * 4], &X_m[i * 4], 32);
                snap_steps[i] = 0;
                last_jmp_id[i] = 0xFFFFFFFFu;
                cur_step_idx[i] = get_step_idx(&X_m[i * 4], N_STEPS) | ((Y_m[i * 4] & 1) ? INV_FLAG : 0);
            };

            while (search_in_progress.load(std::memory_order_acquire)) {
                if (local_iters_accum > 0) {
                    total_iters.fetch_add(local_iters_accum, std::memory_order_relaxed);
                    local_iters_accum = 0;
                }
                snapoint_pause(sync_jac);
                if (!search_in_progress.load(std::memory_order_acquire)) break;

                local_iters_accum += local_count;
                if (local_iters_accum >= 16384) {
                    total_iters.fetch_add(local_iters_accum, std::memory_order_relaxed);
                    local_iters_accum = 0;
                }

                for (int i = 0; i < local_count; i++) {
                    uint32_t jmp_id = cur_step_idx[i];
                    uint32_t step_idx = jmp_id & ~INV_FLAG;
                    last_jmp_id[i] = jmp_id;

                    const StepEntry& se = step_table[step_idx];
                    if (jmp_id & INV_FLAG) {
                        fast_scalar_sub(&A_m[i * 4], &A_m[i * 4], se.a);
                    } else {
                        fast_scalar_add(&A_m[i * 4], &A_m[i * 4], se.a);
                    }

                    modSubP(&dx[i * 4], se.x, &X_m[i * 4]);

                    if ((dx[i * 4] | dx[i * 4 + 1] | dx[i * 4 + 2] | dx[i * 4 + 3]) == 0) {
                        dx[i * 4] = 1;
                    }
                }

                memcpy(&scratch_prefix[0], &dx[0], 32);
                for (int i = 1; i < local_count; i++) {
                    modMulK1(&scratch_prefix[i * 4], &scratch_prefix[(i - 1) * 4], &dx[i * 4]);
                }

                uint64_t current_inv[4];
                modinvP(current_inv, &scratch_prefix[(local_count - 1) * 4]);

                for (int i = local_count - 1; i > 0; i--) {
                    uint64_t prev_dx[4];
                    memcpy(prev_dx, &dx[i * 4], 32);
                    modMulK1(&dx[i * 4], current_inv, &scratch_prefix[(i - 1) * 4]);
                    modMulK1(current_inv, current_inv, prev_dx);
                }
                memcpy(&dx[0], current_inv, 32);

                for (int i = 0; i < local_count; i++) {
                    uint32_t jmp_id = cur_step_idx[i];
                    uint32_t step_idx = jmp_id & ~INV_FLAG;
                    const StepEntry& se = step_table[step_idx];
                    const uint64_t* step_y = (jmp_id & INV_FLAG) ? se.neg_y : se.y;

                    uint64_t dy[4], lmb[4], lmb2[4], new_x[4], tmp[4], new_y[4];
                    modSubP(dy, step_y, &Y_m[i * 4]);
                    modMulK1(lmb, dy, &dx[i * 4]);
                    modSquareK1(lmb2, lmb);
                    modSubP(new_x, lmb2, &X_m[i * 4]);
                    modSubP(new_x, new_x, se.x);
                    modSubP(tmp, &X_m[i * 4], new_x);
                    modMulK1(new_y, lmb, tmp);
                    modSubP(new_y, new_y, &Y_m[i * 4]);
                    memcpy(&X_m[i * 4], new_x, 32);
                    memcpy(&Y_m[i * 4], new_y, 32);

                    uint32_t next_s_idx = get_step_idx(new_x, N_STEPS);
                    bool next_y_odd = new_y[0] & 1;

                    if (last_jmp_id[i] != 0xFFFFFFFFu) {
                        uint32_t next_jmp_id = next_s_idx | (next_y_odd ? 0 : INV_FLAG);
                        if (last_jmp_id[i] == next_jmp_id) {
                            next_s_idx = (next_s_idx + 1) & (N_STEPS - 1);
                            total_escapes.fetch_add(1, std::memory_order_relaxed);
                        }
                    }

                    cur_step_idx[i] = next_s_idx | (next_y_odd ? INV_FLAG : 0);

                    bool cycle_hit = (
                        new_x[0] == snap_x[i * 4 + 0] &&
                        new_x[1] == snap_x[i * 4 + 1] &&
                        new_x[2] == snap_x[i * 4 + 2] &&
                        new_x[3] == snap_x[i * 4 + 3]
                    );

                    if (cycle_hit) {
                        total_cycles.fetch_add(1, std::memory_order_relaxed);
                        uint32_t esc_count = static_cast<uint32_t>((snap_steps[i] >> 48) & 0xFF);
                        if (esc_count < 3) {
                            next_s_idx = (next_s_idx + 1) & (N_STEPS - 1);
                            if (last_jmp_id[i] != 0xFFFFFFFFu) {
                                uint32_t next_jmp_id = next_s_idx | (next_y_odd ? 0 : INV_FLAG);
                                if (last_jmp_id[i] == next_jmp_id) {
                                    next_s_idx = (next_s_idx + 1) & (N_STEPS - 1);
                                }
                            }
                            cur_step_idx[i] = next_s_idx | (next_y_odd ? INV_FLAG : 0);
                            total_escapes.fetch_add(1, std::memory_order_relaxed);
                            memcpy(&snap_x[i * 4], new_x, 32);
                            snap_steps[i] = (static_cast<uint64_t>(esc_count + 1) << 48);
                        } else {
                            restart_walker_in_batch(i);
                            continue;
                        }
                    } else {
                        uint64_t count = snap_steps[i] & 0x0000FFFFFFFFFFFFULL;
                        uint64_t esc_count = snap_steps[i] >> 48;
                        count++;

                        if (__builtin_expect((count & ((DP_BITS <= 3) ? 0ULL : ((1ULL << (DP_BITS - 3)) - 1ULL))) == 0, 0)) {
                            const uint256_t& bound_chk = (((id_start + i) & 1) == 0) ? gk : qk;
                            if ((count >= max_trail_steps || (key_range > 3 && out_of_bounds(&A_m[i * 4], bound_chk))) && !DP(new_x, DP_BITS)) {
                                restart_walker_in_batch(i);
                                continue;
                            }
                        }

                        if ((count & (count - 1)) == 0) {
                            memcpy(&snap_x[i * 4], new_x, 32);
                            if (count >= 1024) {
                                esc_count = 0;
                            }
                        }
                        snap_steps[i] = (esc_count << 48) | (count & 0x0000FFFFFFFFFFFFULL);
                    }

                    if (!DP(new_x, DP_BITS)) continue;

                    WalkState* w = &walkers_state[id_start + i];
                    memcpy(w->a.limbs, &A_m[i * 4], 32);
                    try {
                        std::vector<DPEntry> colliding_entries;
                        if (key_range > 3 && out_of_bounds(&A_m[i * 4], (((id_start + i) & 1) == 0) ? gk : qk)) {
                            dp_table.if_contains(X_m[i * 4 + 0], [&](const auto& bucket) {
                                for (const auto& entry : bucket.second) {
                                    if (entry.x[1] == X_m[i * 4 + 1] && entry.x[2] == X_m[i * 4 + 2] && entry.x[3] == X_m[i * 4 + 3]) {
                                        if (compare_uint256(w->a, entry.a) != 0 || compare_uint256(w->b, entry.b) != 0) {
                                            colliding_entries.push_back(entry);
                                        }
                                    }
                                }
                            });
                        }
                        else {
                            dp_table.lazy_emplace_l(X_m[i * 4 + 0], [&](auto& bucket) {
                                auto& dps = bucket.second;
                                bool exact_same_state = false;
                                bool has_same_type = false;
                                for (const auto& entry : dps) {
                                    if (entry.x[1] == X_m[i * 4 + 1] && entry.x[2] == X_m[i * 4 + 2] && entry.x[3] == X_m[i * 4 + 3]) {
                                        if (compare_uint256(w->a, entry.a) == 0 && compare_uint256(w->b, entry.b) == 0) {
                                            exact_same_state = true;
                                        } else {
                                            colliding_entries.push_back(entry);
                                        }
                                        if (compare_uint256(w->b, entry.b) == 0) {
                                            has_same_type = true;
                                        }
                                    }
                                }
                                if (!exact_same_state && !has_same_type) {
                                    DPEntry new_entry;
                                    std::memcpy(new_entry.x, &X_m[i * 4], sizeof(new_entry.x));
                                    new_entry.a = w->a;
                                    new_entry.b = w->b;
                                    dps.push_back(new_entry);
                                }
                            }, [&](auto bucket) {
                                DPEntry entry;
                                std::memcpy(entry.x, &X_m[i * 4], sizeof(entry.x));
                                entry.a = w->a;
                                entry.b = w->b;
                                bucket(X_m[i * 4 + 0], std::vector<DPEntry>{entry});
                            } );
                        }

                        bool solved = false;
                        if (!colliding_entries.empty()) {
                            auto test_key = [&](const uint64_t* candidate_k) -> bool {
                                uint256_t k_tmp;
                                k_tmp.limbs[0] = candidate_k[0]; k_tmp.limbs[1] = candidate_k[1];
                                k_tmp.limbs[2] = candidate_k[2]; k_tmp.limbs[3] = candidate_k[3];
                                k_tmp = mod_add_N(k_tmp, shift_scalar);
                                uint64_t real_k[4];
                                real_k[0] = k_tmp.limbs[0]; real_k[1] = k_tmp.limbs[1];
                                real_k[2] = k_tmp.limbs[2]; real_k[3] = k_tmp.limbs[3];
                                unsigned char test_pub[33];
                                generatePublicKey(preCompG, preCompGphi, test_pub, real_k, windowSize);
                                if (memcmp(test_pub, target_pubkey.data(), 33) == 0) {
                                    memcpy(k.limbs, real_k, 32);
                                    return true;
                                }
                                return false;
                            };

                            for (const auto& found_dp : colliding_entries) {
                                uint256_t da, db;
                                if (compare_uint256(w->a, found_dp.a) >= 0) da = sub_uint256(w->a, found_dp.a);
                                else da = sub_uint256(N, sub_uint256(found_dp.a, w->a));
                                if (compare_uint256(found_dp.b, w->b) >= 0) db = sub_uint256(found_dp.b, w->b);
                                else db = sub_uint256(N, sub_uint256(w->b, found_dp.b));

                                if (!scalarIsZero(db.limbs)) {
                                    uint64_t res_k[4];
                                    uint256_t res_k_256;
                                    if (db.limbs[0] == 1 && db.limbs[1] == 0 && db.limbs[2] == 0 && db.limbs[3] == 0) {
                                        res_k_256 = da;
                                    } else {
                                        res_k_256 = sub_uint256(N, da);
                                    }
                                    memcpy(res_k, res_k_256.limbs, 32);
                                    uint64_t neg_k[4];
                                    scalarNeg(neg_k, res_k);

                                    if (test_key(res_k) || test_key(neg_k)) {
                                        solved_collision_type.store((w->b.limbs[0] == 1 && found_dp.b.limbs[0] == 1) ? 2 : 1, std::memory_order_relaxed);
                                        solved = true;
                                        break;
                                    }
                                }

                                if (!solved) {
                                    uint256_t da_sum = mod_add_N(w->a, found_dp.a);
                                    uint256_t db_sum = mod_add_N(w->b, found_dp.b);
                                    if (!scalarIsZero(db_sum.limbs)) {
                                        uint256_t inv_db_sum = modinv(db_sum, N);
                                        uint64_t neg_da[4];
                                        memcpy(neg_da, da_sum.limbs, 32);
                                        scalarNeg(neg_da, neg_da);
                                        uint64_t res_k[4];
                                        scalarMul(res_k, neg_da, inv_db_sum.limbs);
                                        uint64_t neg_k[4];
                                        scalarNeg(neg_k, res_k);

                                        if (test_key(res_k) || test_key(neg_k)) {
                                            solved_collision_type.store((w->b.limbs[0] == 1 && found_dp.b.limbs[0] == 1) ? 2 : 1, std::memory_order_relaxed);
                                            solved = true;
                                            break;
                                        }
                                    }
                                }
                            }
                        }

                        if (solved) {
                            search_in_progress.store(false, std::memory_order_release);
                            break;
                        }

                        restart_walker_in_batch(i);
                    } 
                    catch (const std::exception& e) {
                        std::cerr << RED << "\n[Thread Error]: " << e.what() << RESET << std::endl;
                        search_in_progress.store(false);
                        return;
                    }
                }
            }
            if (local_iters_accum > 0) {
                total_iters.fetch_add(local_iters_accum, std::memory_order_relaxed);
                local_iters_accum = 0;
            }
            sync_jac();
        } catch (const std::exception& e) {
            std::cerr << RED << "\n[Thread Error]: " << e.what() << RESET << std::endl;
            search_in_progress.store(false);
        } catch (...) {
            std::cerr << RED << "\n[Thread Error]:" << RESET << std::endl;
            search_in_progress.store(false);
        }
    };

    std::thread progress_thread([&]() {
        const long double M = ldexpl(1.0L, (key_range - 1));
        const long double prob_50 = sqrtl(2.0L * logl(2.0L));
        using Clock = std::chrono::steady_clock;
        auto last = Clock::now();
        unsigned long long prev_iters = total_iters.load(std::memory_order_relaxed);

        while (search_in_progress.load(std::memory_order_acquire)) {
            auto now = Clock::now();
            auto elapsed_ms = std::chrono::duration_cast<std::chrono::milliseconds>(now - last).count();
            if (elapsed_ms >= 1000) {
                unsigned long long current_iters = total_iters.load(std::memory_order_relaxed);
                unsigned long long delta_iters = (current_iters >= prev_iters) ? (current_iters - prev_iters) : current_iters;          
                prev_iters = current_iters;
                ops_ps = (elapsed_ms > 0) ? static_cast<unsigned long long>((static_cast<long double>(delta_iters) * 1000.0L) / static_cast<long double>(elapsed_ms)) : delta_iters;
                long double k_iters = (long double)current_iters;
                long double d = (k_iters * k_iters) / (2.0L * M);
                long double prob = (1.0L - expl(-d)) * 100.0L;
                last = now;
                std::string snapointStatus = snapoint_path.empty() ? "Off" : (resumed_snapoint ? "Restored/" : "") + std::to_string(snapoint_saves.load(std::memory_order_relaxed));
                if (snapoint_errors.load(std::memory_order_relaxed) > 0) snapointStatus += " Err:" + std::to_string(snapoint_errors.load(std::memory_order_relaxed));
                std::this_thread::sleep_for(std::chrono::seconds(2));

                const auto exp_time = [&]() -> long double
                {
                    if (ops_ps == 0) return 0.0L;
                    const long double theta = std::ldexp(1.0L, -DP_BITS);
                    const long double t = static_cast<long double>(cores) / static_cast<long double>(ops_ps);
                    const long double exp_steps = (prob_50 * std::pow(2.0L, (key_range - 1) / 2.0L)) / static_cast<long double>(cores) + (1.0L / theta);
                    return exp_steps * t;
                };

                const long double time = exp_time();
                const long double minutes = time / 60.0L;
                const long double hours   = minutes / 60.0L;
                const long double days    = hours / 24.0L;
                const long double years   = days / 365.25L;

                std::string exp_time_str;

                if (time < 60.0L)
                {
                    exp_time_str = "~" + format_time(time) + " seconds";
                }
                else if (minutes < 60.0L)
                {
                    exp_time_str = "~" + format_time(minutes) + " minutes";
                }
                else if (hours < 24.0L)
                {
                    exp_time_str = "~" + format_time(hours) + " hours";
                }
                else if (days < 365.25L)
                {
                    exp_time_str = "~" + format_time(days) + " days";
                }
                else
                {
                    exp_time_str = "~" + format_time(years) + " years";
                }

                std::cout << CYAN << "\033[6A\r"
                    << "\033[2KTotal Ops/1s: " << RESET << GREEN
                    << format_number(ops_ps) << RESET
                    << "\n"
                    << CYAN << "\033[2KDetected Cycles: " << RESET << GREEN
                    << format_number(total_cycles.load()) << RESET
                    << "\n"   
                    << CYAN << "\033[2KSnapoints: " << RESET << GREEN
                    << snapointStatus << RESET
                    << "\n"
                    << CYAN << "\033[2KExpected Time: " << RESET << GREEN
                    << exp_time_str << RESET
                    << "\n"
                    << CYAN << "\033[2KCollision Probability: " << RESET << GREEN
                    << std::fixed << std::setprecision(8)
                    << prob << "...%" << RESET
                    << "\n\n" <<
                std::flush;

                int current_prob = static_cast<int>(prob);
                if (current_prob > 100) current_prob = 100;
                if (current_prob < 0)   current_prob = 0;

                static int last_printed_prob = -1;

                if (current_prob != last_printed_prob && current_prob >= 0 && current_prob <= 100) {
                    last_printed_prob = current_prob;
                    loading_bar(static_cast<uint64_t>(current_prob), 100ULL, "");
                }
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(200));
        }
    });

    std::vector<std::thread> threads;
    if (WALKERS == 0) {
        search_in_progress.store(false, std::memory_order_release);
        progress_thread.join();
        return k;
    }

    if (cores == 0) cores = 1;
    cores = std::min<unsigned int>(cores, WALKERS);
    int chunk = (cores > 0) ? (WALKERS / cores) : WALKERS;
    if (chunk == 0) chunk = 1;
    snapoint_thread_count = cores;

    for (unsigned int t = 0; t < cores; t++) {
        int start = t * chunk;
        int end = (t == cores - 1) ? WALKERS : start + chunk;
        threads.emplace_back(worker, start, end);
    }

    std::thread snapoint_thread;
    if (!snapoint_path.empty() && snaptime_sec > 0) {
        snapoint_thread = std::thread([&]() {
            while (search_in_progress.load(std::memory_order_acquire)) {
                int64_t waited_ms = 0;
                int64_t interval_ms = static_cast<int64_t>(snaptime_sec) * 1000;
                while (waited_ms < interval_ms && search_in_progress.load(std::memory_order_acquire)) {
                    std::this_thread::sleep_for(std::chrono::milliseconds(200));
                    waited_ms += 200;
                }
                if (!search_in_progress.load(std::memory_order_acquire)) break;
                save_coordinated_snapoint();
            }
        });
    }

    for (auto& th : threads) {
        if (th.joinable()) th.join();
    }

    search_in_progress.store(false, std::memory_order_release);
    {
        std::lock_guard<std::mutex> lock(snapoint_mutex);
        snapoint_requested = false;
    }
    snapoint_cv.notify_all();
    if(snapoint_thread.joinable()) snapoint_thread.join();
    if(progress_thread.joinable()) progress_thread.join();

    {
        long double raw_ops = static_cast<long double>(total_iters.load());
        long double n = std::ldexp(1.0L, key_range - 1);
        long double m_procs = static_cast<long double>(cores);
        long double q = 1.0L;
        long double theta = std::ldexp(1.0L, -DP_BITS);
        long double expected_dp_delay = 1.0L / theta;
        long double ghost_penalty = m_procs * expected_dp_delay;
        long double clean_ops = (raw_ops > ghost_penalty) ? (raw_ops - ghost_penalty) : raw_ops;

        sqrtM = std::sqrt(n);
        kFactor = clean_ops / sqrtM;
        ops = static_cast<unsigned long long>(clean_ops);

        long double pi = std::acos(-1.0L);
        long double t_cost = 1.0L;
        long double gr_const = (5.0L * std::sqrt(2.0L) / 4.0L - 1.0L) * std::sqrt(pi);
        long double sqrt_term = gr_const * std::sqrt(n / q);
        long double term1 = sqrt_term / m_procs;
        long double term2 = expected_dp_delay;
        long double T = (term1 + term2) * t_cost;
        (void)T;
    }

    {
        const long double pi = std::acos(-1.0L);
        const long double wild_wild_mean = std::sqrt(pi / 3.0L);   // ~1.02332671
        const long double tame_wild_center = std::sqrt(pi / 2.0L); // ~1.25331414
        const long double tame_wild_global = (5.0L * std::sqrt(2.0L) / 4.0L - 1.0L) * std::sqrt(pi); // ~1.36044391
        const int COL_TYPE = solved_collision_type.load(std::memory_order_relaxed);
        std::cout << "\n\n";
        if (COL_TYPE == 2) {
            std::cout << GREEN << "[COLLISION TYPE]: " << RESET << PINK << "Wild & Wild (P1 = -P2, db_sum = 2 mod N)" << RESET << "\n"
                      << CYAN  << "[THEORETICAL MEAN]: " << RESET << GREEN << "sqrt(pi / 3) * sqrt(N) ~= "
                      << std::fixed << std::setprecision(6) << static_cast<double>(wild_wild_mean) << " * sqrt(N)" << RESET
                      << " (combining Tame-Wild + Wild-Wild opposite-sign in central region |x| < 1/4)\n"
                      << CYAN  << "[PAPER REF]: " << RESET << "Extension of Galbraith & Ruprai (PKC 2010, Sec. 4, Thm. 3) with {P, -P} & 2^(-1) mod N\n";
        } else if (COL_TYPE == 1) {
            std::cout << GREEN << "[COLLISION TYPE]: " << RESET << PINK << "Tame & Wild (db = +-1)" << RESET << "\n"
                      << CYAN  << "[THEORETICAL MEAN]: " << RESET << GREEN
                      << "sqrt(pi / 2) ~= " << std::fixed << std::setprecision(6) << static_cast<double>(tame_wild_center) << " (center |x| <= 1/4) | "
                      << "(5*sqrt(2)/4 - 1)*sqrt(pi) ~= " << static_cast<double>(tame_wild_global) << " (global avg)" << RESET << "\n"
                      << CYAN  << "[PAPER REF]: " << RESET << "Galbraith & Ruprai (PKC 2010, Sec. 4, Thm. 3 & Thm. 4, pp. 10-11)\n";
        }
    }

    for (auto& w : walkers_state) {
        if (w.buffers != nullptr) {
            delete w.buffers;
            w.buffers = nullptr;
        }
    }

    dp_table.clear();
    auto end_time = std::chrono::system_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::seconds>(end_time - start_time);
    std::cout << "\n" << std::endl;
    std::cout << CYAN << "Total duration: " << RESET << PINK << std::setw(2) << std::setfill('0') << duration.count() / 3600 << ":" << std::setw(2) << std::setfill('0') << (duration.count() % 3600) / 60 << ":" << std::setw(2) << std::setfill('0') << duration.count() % 60 << RESET;
    std::cout << "\n";
    return k;
}

void save_key(const std::string& pub_key_hex, const uint256_t& priv_key) {
    std::ofstream outfile("DISCRETE_LOGS_SOLVED", std::ios::app);
    if (outfile.is_open()) {
        outfile << pub_key_hex << " : " << uint256_to_hex(priv_key) << "\n";
        outfile.close();
        std::cout << ORANGE << "[INFO!] " << RESET << "Key successfully saved in " << RESET << BLUE << "DISCRETE_LOGS_SOLVED" << RESET << std::endl;
    } else {
        std::cerr << RED << "[ERROR!] We were unable to open the file to save the key!" << RESET << std::endl;
    }
}

std::string EncodeBase58(const std::vector<unsigned char>& data) {
    std::vector<int> digits;
    for (unsigned char byte : data) {
        int carry = byte;
        for (size_t j = 0; j < digits.size(); ++j) {
            carry += digits[j] * 256;
            digits[j] = carry % 58;
            carry /= 58;
        }
        while (carry > 0) {
            digits.push_back(carry % 58);
            carry /= 58;
        }
    }
    std::string result;
    for (unsigned char byte : data) { if (byte == 0) result += '1'; else break; }
    for (auto it = digits.rbegin(); it != digits.rend(); ++it) { result += BASE_58[*it]; }
    return result;
}

std::vector<unsigned char> DoubleSHA256(const std::vector<unsigned char>& data) {
    std::vector<unsigned char> hash1(SHA256_DIGEST_LENGTH);
    std::vector<unsigned char> hash2(SHA256_DIGEST_LENGTH);
    SHA256(data.data(), data.size(), hash1.data());
    SHA256(hash1.data(), hash1.size(), hash2.data());
    return hash2;
}

std::string EncodeBase58Check(const std::vector<unsigned char>& payload) {
    std::vector<unsigned char> hash = DoubleSHA256(payload);
    std::vector<unsigned char> dataToEncode = payload;
    dataToEncode.insert(dataToEncode.end(), hash.begin(), hash.begin() + 4);
    return EncodeBase58(dataToEncode);
}

std::string HexToWif(const std::string& hexKey) {
    std::vector<unsigned char> keyBytes = hex_to_bytes(hexKey);
    std::vector<unsigned char> payload;
    payload.push_back(0x80);
    payload.insert(payload.end(), keyBytes.begin(), keyBytes.end());
    payload.push_back(0x01);
    return EncodeBase58Check(payload);
}

static bool parse_int_safe(const std::string& str, int& out_val, int min_val, int max_val, const std::string& param_name) {
    if (str.empty()) {
        std::cerr << RED << "[ERROR] Parameter '" << param_name << "' value cannot be empty." << RESET << std::endl;
        return false;
    }
    char* endptr = nullptr;
    errno = 0;
    long val = std::strtol(str.c_str(), &endptr, 10);
    if (errno == ERANGE || val < min_val || val > max_val) {
        std::cerr << RED << "[ERROR] Parameter '" << param_name << "' value out of range [" 
                  << min_val << " - " << max_val << "]: " << str << RESET << std::endl;
        return false;
    }
    if (endptr == str.c_str() || *endptr != '\0') {
        std::cerr << RED << "[ERROR] Invalid integer format for parameter '" << param_name << "': " 
                  << str << RESET << std::endl;
        return false;
    }
    out_val = static_cast<int>(val);
    return true;
}

static bool validate_hex_pubkey(const std::string& hex) {
    if (hex.length() != 66) {
        std::cerr << RED << "[ERROR] The Compressed Public Key Must Be Exactly 66 Characters Long, Prefix 02/03 + 64 Hex." << RESET << std::endl;
        std::cerr << "Current Length: " << hex.length() << std::endl;
        return false;
    }
    std::string prefix = hex.substr(0, 2);
    if (prefix != "02" && prefix != "03") {
        std::cerr << RED << "[ERROR] Unusual Compressed Key Prefix: " << prefix << ", Expected: 02/03." << RESET << std::endl;
        std::cerr << "Prefix Entered: " << prefix << std::endl;
        return false;
    }
    for (size_t i = 2; i < 66; ++i) {
        if (!std::isxdigit(static_cast<unsigned char>(hex[i]))) {
            std::cerr << RED << "[ERROR] Invalid hexadecimal character at position " << i << ": '" << hex[i] << "'" << RESET << std::endl;
            return false;
        }
    }
    return true;
}

int main(int argc, char* argv[]) {
    std::string pub_key_hex;
    int key_range = 0;
    int walkers = 0;
    int dp = -1;
    std::string snapoint_path;

    bool has_pubkey = false;
    bool has_keyrange = false;
    bool has_walkers = false;

    if (argc == 1) {
        std::cout << "The Parameters Cannot Be Empty!" << std::endl;
        return 1;
    }

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];

        if (arg.rfind("--", 0) == 0) {
            std::string option = arg.substr(0, arg.find('='));

            for (int j = 1; j < i; ++j) {
                std::string previous = argv[j];

                if (previous.rfind("--", 0) != 0) {
                    continue;
                }

                previous = previous.substr(0, previous.find('='));

                if (option == previous) {
                    std::cerr << RED << "[ERROR] Duplicate option: " << option << RESET << std::endl;
                    return 1;
                }
            }
        }

        if (arg == "--pubkey") {
            if (i + 1 >= argc) {
                std::cerr << RED << "[ERROR] Missing value for --pubkey" << RESET << std::endl;
                return 1;
            }
            pub_key_hex = argv[++i];
            has_pubkey = true;
        } else if (arg == "--keyrange") {
            if (i + 1 >= argc || !parse_int_safe(argv[++i], key_range, 2, 256, "--keyrange")) {
                if(i + 1 >= argc) {
                    std::cerr << RED << "[ERROR] Missing value for --keyrange" << RESET << std::endl;
                } else {
                    std::cerr << RED << "[ERROR] Invalid value for --keyrange" << RESET << std::endl;
                }
                return 1;
            }
            has_keyrange = true;
        } else if (arg == "--walkers") {
            if (i + 1 >= argc || !parse_int_safe(argv[++i], walkers, 2048, 1048576, "--walkers")) {
                if(i + 1 >= argc) {
                    std::cerr << RED << "[ERROR] Missing value for --walkers" << RESET << std::endl;
                } else {
                    std::cerr << RED << "[ERROR] Invalid value for --walkers" << RESET << std::endl;
                }
                return 1;
            }
            has_walkers = true;
        } else if (arg == "--dp") {
            if (i + 1 >= argc || !parse_int_safe(argv[++i], dp, 1, 16, "--dp")) {
                if(i + 1 >= argc) {
                    std::cerr << RED << "[ERROR] Missing value for --dp" << RESET << std::endl;
                } else {
                    std::cerr << RED << "[ERROR] Invalid value for --dp" << RESET << std::endl;
                }
                return 1;
            }
        } else if (arg == "--snaptime") {
            int st = 0;
            if (i + 1 >= argc || !parse_int_safe(argv[++i], st, 0, 86400, "--snaptime")) {
                if(i + 1 >= argc) {
                    std::cerr << RED << "[ERROR] Missing value for --snaptime" << RESET << std::endl;
                } else {
                    std::cerr << RED << "[ERROR] Invalid value for --snaptime" << RESET << std::endl;
                }
                return 1;
            }
            snaptime_sec = st;
        } else if (arg == "--t") {
            int t_val = 0;
            if (i + 1 >= argc || !parse_int_safe(argv[++i], t_val, 1, 1024, "--t")) {
                if(i + 1 >= argc) {
                    std::cerr << RED << "[ERROR] Missing value for --t" << RESET << std::endl;
                } else {
                    std::cerr << RED << "[ERROR] Invalid value for --t" << RESET << std::endl;
                }
                return 1;
            }
            cores = static_cast<unsigned int>(t_val);
        } else {
            std::cout << BLUE << "---------------------------------------------------------------------------" << RESET << std::endl;
            std::cerr << ORANGE << "[USAGE]: " << RESET << GREEN << argv[0] << RESET << " --? <?> --? <?> --? <?>\n"
            << GREEN << "*" << RESET << " --pubkey        => Compressed Public Key        <hex> ("<< RED << "*" << RESET << "Required)\n"
            << GREEN << "*" << RESET << " --keyrange      => Key Range Bits               <int> ("<< RED << "*" << RESET << "Required)\n"
            << GREEN << "*" << RESET << " --walkers       => Number Of Walkers            <int> ("<< RED << "*" << RESET << "Required)\n"
            << GREEN << "*" << RESET << " --dp            => Distinguished Points Bits    <int> ("<< GREEN << "*" << RESET << "Optional)\n"
            << GREEN << "*" << RESET << " --snaptime      => Snapoints Seconds            <int> 0 disables periodic saves ("<< GREEN << "*" << RESET << "Optional)\n"
            << GREEN << "*" << RESET << " --t             => Work Threads                 <int> ("<< GREEN << "*" << RESET << "Optional)\n";
            std::cout << BLUE << "---------------------------------------------------------------------------" << RESET << std::endl;
            return 1;
        }
    }

    if (!has_pubkey || !has_keyrange || !has_walkers) {
        std::cerr << RED << "[ERROR] Missing required parameters: --pubkey, --keyrange, and --walkers are mandatory." << RESET << std::endl;
        return 1;
    }

    if (!validate_hex_pubkey(pub_key_hex)) {
        return 1;
    }

    std::vector<unsigned char> target_pubkey;
    try {
        target_pubkey = hex_to_bytes(pub_key_hex);
    } catch (const std::exception& e) {
        std::cerr << RED << "[ERROR] Hex conversion error: " << e.what() << RESET << std::endl;
        return 1;
    }

    ECPointAffine target_affine{};
    if (!decompressAndValidatePublicKey(&target_affine, target_pubkey.data())) {
        std::cerr << RED << "[ERROR] Invalid public key: Point is not on secp256k1 curve or out of field bounds." << RESET << std::endl;
        return 1;
    }

    std::cout << BLUE << "---------------------------------------------------------------------------" << RESET << std::endl;
    std::cout << ORANGE << "[INFO] " << RESET << CYAN << "Add a Star to Support this Project ;)\n" << RESET;
    if (dp < 1 || dp > 16) {
        std::cerr << ORANGE << "[INFO] " << RESET << GREEN << "Setting DP automatically..." << RESET << std::endl;
        dp = std::max<int>(1, std::min<int>((key_range - 1) >> 2, 16));
    }

    if (snapoint_path.empty()) {
        snapoint_path = pub_key_hex + ".saved";
    }

    init_secp256k1(key_range);

    std::cout << ORANGE << "[INFO] " << RESET << GREEN << "Press 'Ctrl Z' to Quit" << RESET << std::endl;
    std::cout << ORANGE << "[INFO] " << RESET << GREEN << "Auto Window-Size for secp256k1: " << RESET << PINK << windowSize << RESET << std::endl;
    std::cout << ORANGE << "[INFO] " << RESET << GREEN << "For DP: " << PINK << dp << RESET << GREEN << " the rarity is \033[35m1\033[0m \033[92min " << RESET << PINK << (1ULL << dp) << RESET << GREEN << " points" << RESET << std::endl;
    std::cout << ORANGE << "[INFO] " << RESET << GREEN << "If the indicator exceeds" << RESET << PINK << " 90% " << RESET << GREEN << "without any collisions, decrease --dp <value>" << RESET << std::endl;
    std::cout << ORANGE << "[INFO] " << RESET << GREEN << "DP values of" << RESET << PINK << " 14+ " << RESET << GREEN << "cause more 'collision delay', as they are indicated for long executions in ranges" << RESET << PINK << " >=100 " << RESET << GREEN << "bits" << RESET << std::endl;
    std::cout << ORANGE << "[INFO] " << RESET << GREEN << "Snapoints File: " << RESET << CYAN << snapoint_path << RESET << std::endl;
    std::cout << ORANGE << "[INFO] " << RESET << GREEN << "Snaptime Interval: " << RESET << PINK << snaptime_sec << RESET << GREEN << "s" << RESET << std::endl;

    uint64_t max_throughput = 1024ULL * (static_cast<uint64_t>(cores) / 2);
    
    if (static_cast<uint64_t>(walkers) != max_throughput) {
        std::cout << ORANGE << "[WRNG] For its " << PINK << cores << RESET << ORANGE << " Cores, Maximum Throughput Reached At: ~" << RESET << PINK << max_throughput << RESET << "." << std::endl;
    }
    std::cout << ORANGE << "[INFO] " << RESET << GREEN << "Read more about this in the" << RESET << CYAN << " README " << RESET << std::endl;
    std::cout << BLUE << "---------------------------------------------------------------------------" << RESET << std::endl;

    uint256_t found_key = lambda(pub_key_hex, key_range, walkers, dp, snapoint_path, snaptime_sec);

    auto cleanup_precomp = []() {
        delete[] preCompG; preCompG = nullptr;
        delete[] preCompGphi; preCompGphi = nullptr;
        delete[] preCompH; preCompH = nullptr;
        delete[] preCompHphi; preCompHphi = nullptr;
        delete[] jacNorm; jacNorm = nullptr;
        delete[] jacNormH; jacNormH = nullptr;
        delete[] jacEndo; jacEndo = nullptr;
        delete[] jacEndoH; jacEndoH = nullptr;
    };

    bool is_zero_key = (found_key.limbs[0] == 0 && found_key.limbs[1] == 0 && found_key.limbs[2] == 0 && found_key.limbs[3] == 0);

    if (is_zero_key) {
        std::cerr << RED << "[ERROR] Search terminated without finding a key." << RESET << std::endl;
        cleanup_precomp();
        return 1;
    }

    std::cout << GREEN << "[SUCCESS!] " << RESET << "Collision Found!" << std::endl;

    unsigned char test_pub[33];
    generatePublicKey(preCompG, preCompGphi, test_pub, found_key.limbs, windowSize);

    if (memcmp(test_pub, target_pubkey.data(), 33) != 0) {
        std::cout << RED << "[ERROR!] Incorrect Public Key: " << RESET;
        for (int i = 0; i < 33; i++) printf("%02x", test_pub[i]);
        std::cout << std::dec << std::endl;
    }
    else
    {
        std::cout << GREEN << "[SUCCESS!] " << RESET << "Public Key Match: " << PINK;
        for (int i = 0; i < 33; i++) printf("%02x", test_pub[i]);
        std::cout << RESET << std::dec << std::endl;
    }

    save_key(pub_key_hex, found_key);
    std::cout << ORANGE << "[WIF Key]: " << CYAN << HexToWif(uint256_to_hex(found_key)) << RESET << std::endl;
    std::cout << GREEN << "[Private Key]: " << RESET << gradient_zeros(uint256_to_hex(found_key), DARK_PINK, PINK) << std::endl;

    double key_val = 0;
    for (int i = 0; i < 4; i++) {
        key_val += (double)found_key.limbs[i] * std::pow(2.0, i * 64);
    }

    double range_start = std::pow(2.0, key_range - 1);
    double range_end = std::pow(2.0, key_range);
    double relative_pos = (key_val - range_start) / (range_end - range_start);
    double percentage = relative_pos * 100.0;

    const long double prob_50 = sqrtl(2.0L * logl(2.0L));
    const long double prob_54 = sqrtl(acosl(-1.0L) / 2.0L);
    const long double estimated_ops = prob_50 * std::pow(2.0L, (key_range - 1) / 2.0L);
    const long double statistical_penalty = (double)ops > estimated_ops ? (double)ops - estimated_ops : 0.0L;

    std::string healthK;

    if (kFactor <= prob_50) {
        healthK = " - \033[92mExceptional Statistical Luck!\033[0m";
    }
    else if (kFactor <= prob_54) {
        healthK = " - \033[92mGood Statistical Luck!\033[0m";
    }
    else {
        healthK = " - \033[93mK-Factor Above The Ideal Reference!\033[0m";
    }

    std::cout << CYAN << "[% Of The Range]: " << RESET << PINK << std::fixed << std::setprecision(2) << percentage << "%" << RESET << std::endl;
    std::cout << CYAN << "[K-Factor] : " << RESET << PINK << std::fixed << std::setprecision(4) << (double)kFactor << healthK << RESET << std::endl;
    std::cout << CYAN << "[Estimated OPS]: " << RESET << PINK << format_number(estimated_ops) << RESET << std::endl;
    std::cout << CYAN << "[Total OPS]: " << RESET << PINK << format_number(ops) << RESET << std::endl;
    std::cout << CYAN << "[Statistical Penalty]: " << RESET << PINK << format_number(statistical_penalty) << RESET << std::endl;

    cleanup_precomp();
    return 0;
}