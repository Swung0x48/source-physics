#ifndef IVP_EDGE_ASCENT_INCLUDED
#define IVP_EDGE_ASCENT_INCLUDED

#include <ivu_evaluation.hxx>

#if IVP_ENABLE_X87_EMULATION
#if IVP_X87_CERTIFICATES
// Only the float store is observed. Each term sees at most two
// copies of a subtraction error, one product and two adds. Sixteen
// binary64 units cover both evaluations and the endpoint rounding.
// Squares do not cancel, and below this range we keep the full path.
inline bool ivp_edge_square_store(double x, double y, double z, float &out)
{
    const double square = x * x + y * y + z * z;
    if (!(square > 1e-60 && square < 1e38)) return false;
    const double radius = square * (16.0 / 9007199254740992.0);
    out = float(square - radius);
    return out == float(square + radius);
}
#endif

struct IVP_Edge_Origin
{
    const IVP_DOUBLE *offset;
    const IVP_FLOAT *point;
    template <class Eval>
    void operator()(Eval &fp, IVP_DOUBLE *out) const
    {
        *out = fp.store_double(fp.template dot<0, 1, 2>(offset, point));
    }
};

#if IVP_X87_CERTIFICATES
// Keep fused instructions behind the existing processor check. The
// sign screen runs first and needs no processor-specific arithmetic.
#if IVP_X87_FUSED_STORES
template <class Edge>
__declspec(noinline) bool ivp_edge_fused(const Edge &edge, IVP_DOUBLE &stored, bool &accept)
{
    IVP_Stored_Eval<true> fast;
    accept = edge.evaluate(fast, stored);
    return fast.decided();
}
#endif

template <class Edge>
inline bool ivp_edge_decide(const Edge &edge, IVP_DOUBLE &stored, bool &accept)
{
#if IVP_X87_FUSED_STORES
    if (IVP_X87_Control::has_lanes()) return ivp_edge_fused(edge, stored, accept);
#endif
    IVP_Certified_Eval fast;
    accept = edge.evaluate(fast, stored);
    return fast.decided();
}
#endif

// The edge walk compares the extended value but keeps a double for the
// next iteration. Both decisions belong to the same numeric expression.
struct IVP_Edge_Ascent
{
    const IVP_DOUBLE *offset;
    const IVP_FLOAT *point;
    const IVP_FLOAT *next;
    IVP_DOUBLE distance;
    IVP_DOUBLE best;

    template <class Eval>
    float length(Eval &fp) const
    {
        typename Eval::Vector edge;
        for (int i = 0; i < 3; ++i)
            edge[i] = fp.store_extended(fp(next[i]) - fp(point[i]));
        return fp.store_float(fp.template square<0, 1, 2>(edge));
    }

#if IVP_X87_CERTIFICATES
    template <bool Fused>
    float length(IVP_Stored_Eval<Fused> &fp) const
    {
        float stored;
        if (ivp_edge_square_store(double(next[0]) - point[0], double(next[1]) - point[1],
                                  double(next[2]) - point[2], stored)) return stored;
        return length<IVP_Stored_Eval<Fused> >(fp);
    }
#endif

    template <class Eval>
    bool evaluate(Eval &fp, IVP_DOUBLE &stored) const
    {
        const typename Eval::Value gradient = fp.template dot<0, 1, 2>(offset, next) - fp(distance);
        if (!(gradient > fp(0.0))) return false;
        const IVP_FLOAT length_squared = length(fp);
        const typename Eval::Value scaled = gradient * fp.isqrt(fp(double(length_squared)), 2);
        stored = fp.store_double(scaled);
        return scaled > fp(best);
    }

#if IVP_X87_CERTIFICATES
    bool descending() const
    {
        // The longest path has one product and three sums. Sixteen
        // binary64 units cover both computations and the bound,
        // including subnormal errors below 1e-307 when size > 1e-200.
        const double x = offset[0] * next[0], y = offset[1] * next[1], z = offset[2] * next[2];
        const double size = fabs(x) + fabs(y) + fabs(z) + fabs(distance);
        if (!(size < 1e200 && size > 1e-200)) return false;
        return (x + y) + z - distance < -size * (16.0 / 9007199254740992.0);
    }
#endif

    bool better(IVP_Eval::Borrowed &model, IVP_DOUBLE &stored, bool enabled) const
    {
#if IVP_X87_CERTIFICATES
        if (enabled)
        {
            bool result = false;
            bool known = descending() || ivp_edge_decide(*this, stored, result);
            if (!known)
            {
                IVP_Rounded_Eval retry;
                result = evaluate(retry, stored);
                known = retry.decided();
            }
            if (known)
            {
#if IVP_X87_CERTIFICATES == 2
                IVP_DOUBLE expected;
                const bool accept = evaluate(model, expected);
                ivp_x87_check_store("edge selection", result, accept);
                if (accept) ivp_x87_check_store("edge gradient", stored, expected);
#endif
                return result;
            }
        }
#endif
        (void)enabled;
        return evaluate(model, stored);
    }
};

// Dot products are extended up to the decision. A double here would
// change which edge wins when two gradients straddle the same store.
struct IVP_Edge_Gradient
{
    const IVP_DOUBLE *edge;
    const IVP_DOUBLE *normal;
    IVP_DOUBLE limit;

    enum Search { MINIMUM, MAXIMUM, TWO_EDGES };

    template <int X, int Y, int Z, class Eval>
    static float length(Eval &fp, const IVP_DOUBLE *axis)
    {
        return fp.store_float(fp.template square<X, Y, Z>(axis));
    }
#if IVP_X87_CERTIFICATES
    template <int X, int Y, int Z, bool Fused>
    static float length(IVP_Stored_Eval<Fused> &fp, const IVP_DOUBLE *axis)
    {
        float stored;
        if (ivp_edge_square_store(axis[X], axis[Y], axis[Z], stored)) return stored;
        return fp.store_float(fp.template square<X, Y, Z>(axis));
    }
#endif

    template <Search search, class Eval>
    bool evaluate(Eval &fp, IVP_DOUBLE &stored) const
    {
        typedef typename Eval::Value Value;
        if (search == TWO_EDGES)
        {
            const Value delta = fp.template dot<1, 2, 0>(edge, normal);
            const IVP_DOUBLE distance = fp.store_double(delta);
            if (delta >= fp(0.0)) return false;
            const float n = length<0, 2, 1>(fp, normal);
            const IVP_DOUBLE inverse = ivp_stored_inverse_root(fp, fp(double(n)));
            const float e = length<2, 1, 0>(fp, edge);
            const Value scaled = (fp.isqrt(fp(double(e)), 2) * fp(distance)) * fp(inverse);
            stored = fp.store_double(scaled);
            return !(scaled >= fp(limit));
        }
        const Value dot = search == MINIMUM ? fp.template dot<0, 1, 2>(normal, edge)
                                            : fp.template dot<0, 1, 2>(edge, normal);
        if (!(search == MINIMUM ? fp(0.0) > dot : dot > fp(0.0))) return false;
        const float e = length<0, 1, 2>(fp, edge);
        const Value scaled = dot * fp.isqrt(fp(double(e)), 2);
        stored = fp.store_double(scaled);
        return search == MINIMUM ? fp(limit) > scaled : scaled > fp(limit);
    }

#if IVP_X87_CERTIFICATES
    template <Search search>
    struct Candidate
    {
        const IVP_Edge_Gradient &gradient;

        template <class Eval>
        bool evaluate(Eval &fp, IVP_DOUBLE &stored) const
        {
            return gradient.evaluate<search>(fp, stored);
        }
    };

    // A wrong sign rejects the edge, with no observed store. As for
    // descending(), allow for subnormal products in binary64.
    template <Search search>
    bool wrong_sign() const
    {
        const double x = edge[0] * normal[0], y = edge[1] * normal[1], z = edge[2] * normal[2];
        const double size = fabs(x) + fabs(y) + fabs(z);
        const double dot = search == TWO_EDGES ? (y + z) + x : (x + y) + z;
        const double bound = size * (16.0 / 9007199254740992.0);
        return size < 1e200 && size > 1e-200 && (search == MAXIMUM ? dot < -bound : dot > bound);
    }
#endif

    template <Search search>
    bool select(IVP_DOUBLE &best) const
    {
        const IVP_X87_Control control = IVP_X87_Control::current();
        IVP_DOUBLE stored;
#if IVP_X87_CERTIFICATES
        if (ivp_x87_can_certify(control))
        {
            bool accept = false;
            const Candidate<search> candidate = {*this};
            bool known = wrong_sign<search>() || ivp_edge_decide(candidate, stored, accept);
            if (!known)
            {
                IVP_Rounded_Eval retry;
                accept = evaluate<search>(retry, stored);
                known = retry.decided();
            }
            if (known)
            {
#if IVP_X87_CERTIFICATES == 2
                IVP_X87_Arithmetic model(control);
                IVP_Eval::Borrowed check(model);
                IVP_DOUBLE expected;
                ivp_x87_check_store("gradient comparison", accept, evaluate<search>(check, expected));
                if (accept) ivp_x87_check_store("gradient store", stored, expected);
#endif
                if (accept) best = stored;
                return accept;
            }
        }
#endif
        IVP_X87_Arithmetic model(control);
        IVP_Eval::Borrowed fp(model);
        if (!evaluate<search>(fp, stored)) return false;
        best = stored;
        return true;
    }
};

struct IVP_Edge_Side
{
    const IVP_DOUBLE *direction;
    const IVP_DOUBLE *normal;
    template <class Eval>
    void operator()(Eval &fp, float *out) const
    {
        *out = fp.store_float(fp.template dot<0, 1, 2>(direction, normal));
    }
};
#endif
#endif
