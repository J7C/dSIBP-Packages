// FlintNDE 引擎数值工具：FLINT RAII 包装、Wolfram 数值文本规整、letter 部件的
// 有理/十进制双态解析与精度换算。
#ifndef FLINTNDE_ENGINE_UTIL_HPP
#define FLINTNDE_ENGINE_UTIL_HPP

#include <cctype>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "flint/acb.h"
#include "flint/acb_mat.h"
#include "flint/arb.h"
#include "flint/fmpq.h"
#include "flint/fmpz.h"

namespace fnde {

// 与 flintnde.core.configure_working_precision 相同的换算：位数 + 32 guard bits。
inline long working_bits(long digits) {
    return static_cast<long>(std::ceil(digits * std::log2(10.0))) + 32;
}

// FLINT C API 无全局精度：FlintNDE 引擎用线程局部精度镜像 python ctx.prec 语义。
inline long& prec_slot() {
    thread_local long precision = 128;
    return precision;
}
inline void set_thread_prec(long bits) { prec_slot() = bits; }
inline long prec() { return prec_slot(); }

struct Acb {
    acb_t value;
    Acb() { acb_init(value); }
    explicit Acb(const acb_t source) {
        acb_init(value);
        acb_set(value, source);
    }
    ~Acb() { acb_clear(value); }
    Acb(const Acb&) = delete;
    Acb& operator=(const Acb&) = delete;
    operator acb_ptr() { return value; }
    operator acb_srcptr() const { return value; }
};

struct Arb {
    arb_t value;
    Arb() { arb_init(value); }
    ~Arb() { arb_clear(value); }
    Arb(const Arb&) = delete;
    Arb& operator=(const Arb&) = delete;
    operator arb_ptr() { return value; }
    operator arb_srcptr() const { return value; }
};

struct AcbMat {
    acb_mat_t matrix;
    explicit AcbMat(long rows, long cols) { acb_mat_init(matrix, rows, cols); }
    explicit AcbMat(const acb_mat_t source) {
        acb_mat_init(matrix, acb_mat_nrows(source), acb_mat_ncols(source));
        acb_mat_set(matrix, source);
    }
    ~AcbMat() { acb_mat_clear(matrix); }
    AcbMat(const AcbMat&) = delete;
    AcbMat& operator=(const AcbMat&) = delete;
    long nrows() const { return acb_mat_nrows(matrix); }
    long ncols() const { return acb_mat_nrows(matrix) == 0 ? 0 : acb_mat_ncols(matrix); }
    acb_ptr at(long row, long col) { return acb_mat_entry(matrix, row, col); }
    acb_srcptr at(long row, long col) const { return acb_mat_entry(matrix, row, col); }
};

// Q(i) 有理数对：极点合并与 exact 判等需要保留 fmpq 层。
struct GaussQ {
    fmpq_t re;
    fmpq_t im;
    GaussQ() {
        fmpq_init(re);
        fmpq_init(im);
    }
    ~GaussQ() {
        fmpq_clear(re);
        fmpq_clear(im);
    }
    GaussQ(const GaussQ&) = delete;
    GaussQ& operator=(const GaussQ&) = delete;
    bool equals(const GaussQ& other) const {
        return fmpq_equal(re, other.re) && fmpq_equal(im, other.im);
    }
};

// Wolfram 数值文本规整：丢弃 `prec 反引号精度后缀（后随数字与点）、把 *^ 换成
// e、十进制尾部裸点补 0。有理串（"3/7"、"-5"）与普通十进制串原样通过，
// 规整结果保持与旧输入等价。
inline std::string clean_wolfram_number_text(const std::string& raw) {
    std::string cleaned;
    cleaned.reserve(raw.size());
    bool in_backtick_suffix = false;
    for (size_t index = 0; index < raw.size(); ++index) {
        const char character = raw[index];
        if (character == '`') {
            in_backtick_suffix = true;
            continue;
        }
        if (in_backtick_suffix) {
            if (std::isdigit(static_cast<unsigned char>(character)) || character == '.') {
                continue;
            }
            in_backtick_suffix = false;
        }
        if (character == '*' && index + 1 < raw.size() && raw[index + 1] == '^') {
            cleaned.push_back('e');
            ++index;
            continue;
        }
        cleaned.push_back(character);
    }
    if (!cleaned.empty() && cleaned.back() == '.') cleaned.push_back('0');
    return cleaned;
}

// 解析 Wolfram InputForm 有理数（"3/7"、"−5"）或十进制串（可带 `prec 后缀与
// *^ 记数）；十进制按当前线程工作精度取球。失败抛异常。
inline void parse_rational_or_decimal(const std::string& text, arb_t out) {
    const std::string cleaned = clean_wolfram_number_text(text);
    if (cleaned == "0") {
        // 稀疏留数矩阵里 "0" 占绝大多数：快速路径绕过 fmpq 机制。
        arb_zero(out);
        return;
    }
    fmpq_t rational;
    fmpq_init(rational);
    if (fmpq_set_str(rational, cleaned.c_str(), 10) == 0) {
        // 与 python-flint ctx.prec 舍入一致：按当前线程工作精度取球。
        arb_set_fmpq(out, rational, prec());
    } else if (arb_set_str(out, cleaned.c_str(), prec()) != 0) {
        fmpq_clear(rational);
        throw std::runtime_error("cannot parse exact scalar string: " + text);
    }
    fmpq_clear(rational);
}

// letter alpha/beta 单个实部/虚部的双态载体：exact 为真时 rational 持有 fmpq
// 精确值；为假时该部件是十进制串。ball 在两种情形都填好（exact 时按当前精度
// 取球），供球语义判零与比较直接使用。
struct LetterPart {
    bool exact = true;
    fmpq_t rational;
    arb_t ball;
    LetterPart() {
        fmpq_init(rational);
        arb_init(ball);
    }
    ~LetterPart() {
        fmpq_clear(rational);
        arb_clear(ball);
    }
    LetterPart(const LetterPart&) = delete;
    LetterPart& operator=(const LetterPart&) = delete;
};

// Parse finite decimal letter coefficients as exact base-ten fractions.
// Normalize the supplied decimal digits, including Wolfram precision suffixes.
// An explicit interval stays in the ball lane.
inline bool decimal_fraction(const std::string& token, fmpq_t value) {
    const auto e = token.find_first_of("eE");
    std::string digits = token.substr(0, e);
    long exponent = 0;
    if (e != std::string::npos) {
        auto power = token.substr(e+1);
        size_t used = 0;
        try { exponent = std::stol(power, &used); }
        catch (const std::exception&) { return false; }
        if (used != power.size() || exponent < -100000 || exponent > 100000) return false;
    }
    const bool negative = !digits.empty() && digits[0] == '-';
    if (negative || (!digits.empty() && digits[0] == '+')) digits.erase(0, 1);
    const auto dot = digits.find('.');
    if (dot != std::string::npos) {
        exponent -= static_cast<long>(digits.size() - dot - 1);
        digits.erase(dot, 1);
    }
    if (digits.empty() || digits.find_first_not_of("0123456789") != std::string::npos)
        return false;
    if (negative) digits.insert(0, "-");
    if (exponent >= 0) digits.append(exponent, '0');
    else digits += "/1" + std::string(-exponent, '0');
    return fmpq_set_str(value, digits.c_str(), 10) == 0;
}

inline void parse_letter_part(const std::string& text, LetterPart& out) {
    const std::string cleaned = clean_wolfram_number_text(text);
    if (cleaned == "0") {
        fmpq_zero(out.rational);
        arb_zero(out.ball);
        out.exact = true;
        return;
    }
    if (fmpq_set_str(out.rational, cleaned.c_str(), 10) == 0 ||
         decimal_fraction(cleaned, out.rational)) {
        if (fmpz_is_zero(fmpq_denref(out.rational)))
            throw std::runtime_error("zero letter denominator");
        fmpq_canonicalise(out.rational);
        out.exact = true;
        arb_set_fmpq(out.ball, out.rational, prec());
        return;
    }
    if (arb_set_str(out.ball, cleaned.c_str(), prec()) != 0) {
        throw std::runtime_error("cannot parse letter coefficient: " + text);
    }
    out.exact = false;
}

// pole = -alpha/beta 于 Q(i)：(a+bi)/(c+di) = ((ac+bd)+(bc-ad)i)/(c^2+d^2)。
inline void gaussian_divide_pole(
    const fmpq_t a, const fmpq_t b, const fmpq_t c, const fmpq_t d, GaussQ& out) {
    fmpq_t ac, bd, bc, ad, c2, d2, denom;
    fmpq_init(ac);
    fmpq_init(bd);
    fmpq_init(bc);
    fmpq_init(ad);
    fmpq_init(c2);
    fmpq_init(d2);
    fmpq_init(denom);
    fmpq_mul(ac, a, c);
    fmpq_mul(bd, b, d);
    fmpq_mul(bc, b, c);
    fmpq_mul(ad, a, d);
    fmpq_mul(c2, c, c);
    fmpq_mul(d2, d, d);
    fmpq_add(denom, c2, d2);
    fmpq_add(out.re, ac, bd);  // -(pole) 实部分子 ac+bd；调用方再取负
    fmpq_neg(out.re, out.re);
    fmpq_sub(out.im, ad, bc);  // -(pole) 虚部分子 = ad-bc = -(bc-ad)
    fmpq_div(out.re, out.re, denom);
    fmpq_div(out.im, out.im, denom);
    fmpq_clear(ac);
    fmpq_clear(bd);
    fmpq_clear(bc);
    fmpq_clear(ad);
    fmpq_clear(c2);
    fmpq_clear(d2);
    fmpq_clear(denom);
}

// 把 Q(i) 值写入 acb（real/imag 分别取 fmpq 的球逼近）。
inline void gauss_to_acb(const GaussQ& source, acb_t out) {
    arb_t re;
    arb_t im;
    arb_init(re);
    arb_init(im);
    arb_set_fmpq(re, source.re, prec());
    arb_set_fmpq(im, source.im, prec());
    acb_set_arb_arb(out, re, im);
    arb_clear(re);
    arb_clear(im);
}

// 中点字符串：对应 python-flint str(digits, radius=False, more=True)。
inline std::string arb_midpoint_string(const arb_t value, long digits) {
    arb_t mid;
    arb_init(mid);
    arb_get_mid_arb(mid, value);
    char* text = arb_get_str(mid, digits, ARB_STR_MORE | ARB_STR_NO_RADIUS);
    arb_clear(mid);
    if (text == nullptr) throw std::runtime_error("arb_get_str failed");
    std::string result(text);
    flint_free(text);
    return result;
}

// 与 flintnde.core.arb_ball_to_json 对应的十进制球记录字段。
inline void arb_ball_fields(const arb_t value, long digits, std::string& midpoint,
                            std::string& radius, long& exponent) {
    fmpz_t m;
    fmpz_t r;
    fmpz_t e;
    fmpz_init(m);
    fmpz_init(r);
    fmpz_init(e);
    arb_get_fmpz_mid_rad_10exp(m, r, e, value, digits);
    char* mtext = fmpz_get_str(nullptr, 10, m);
    char* rtext = fmpz_get_str(nullptr, 10, r);
    midpoint = mtext;
    radius = rtext;
    exponent = static_cast<long>(fmpz_get_si(e));
    flint_free(mtext);
    flint_free(rtext);
    fmpz_clear(m);
    fmpz_clear(r);
    fmpz_clear(e);
}

// 以中点 double 做排序/比较（镜像 flintnde 的 float(x.mid()) 用法）。
inline double arb_mid_double(const arb_t value) {
    arb_t mid;
    arb_init(mid);
    arb_get_mid_arb(mid, value);
    double result = arf_get_d(arb_midref(mid), ARF_RND_NEAR);
    arb_clear(mid);
    return result;
}

}  // namespace fnde

#endif  // FLINTNDE_ENGINE_UTIL_HPP
