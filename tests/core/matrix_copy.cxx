#include <ivp_physics.hxx>
#include <ivu_region.hxx>
#include <ivp_great_matrix.hxx>
#include <ivp_residual.hxx>
#include <ivp_scale_rows.hxx>
#include <ivu_fpu.hxx>
#if IVP_X87_CERTIFICATES
#include <ivp_x87_rows.hxx>
#endif

#include <cstdlib>
#include <cstdio>

#define CHECK(condition) do { if (!(condition)) { std::printf("Failed at line %d\n", __LINE__); return 1; } } while (0)

static void initialize_matrix(IVP_Great_Matrix_Many_Zero *matrix, int columns)
{
    matrix->columns = columns;
    matrix->calc_aligned_row_len();
    matrix->matrix_values = static_cast<IVP_DOUBLE *>(
        std::calloc(columns * matrix->aligned_row_len, sizeof(IVP_DOUBLE)));
    matrix->desired_vector = static_cast<IVP_DOUBLE *>(
        std::calloc(matrix->aligned_row_len, sizeof(IVP_DOUBLE)));
    matrix->result_vector = static_cast<IVP_DOUBLE *>(
        std::calloc(matrix->aligned_row_len, sizeof(IVP_DOUBLE)));
}

static void destroy_matrix(IVP_Great_Matrix_Many_Zero *matrix)
{
    std::free(matrix->matrix_values);
    std::free(matrix->desired_vector);
    std::free(matrix->result_vector);
    matrix->matrix_values = NULL;
    matrix->desired_vector = NULL;
    matrix->result_vector = NULL;
}

int main()
{
    IVP_Region region;
    IVP_Region_Scope scope(&region);
#if IVP_X87_CERTIFICATES
    {
        const double tiny = 1.0 / (1u << 27) / (1u << 28);
        const double row[4] = {tiny, 5, 1, -1}, delta[4] = {1, 0, 1, 1};
        const int order[2] = {2, 0};
        double result;
        CHECK(ivp_try_active_sum(delta, row, order, 2, row[3], &result));
        CHECK(result == tiny);
        CHECK(ivp_try_active_sum(delta, row, order, 0, row[1], &result));
        CHECK(result == 5);
        const double left[] = {1.0, 1e-130, -1, 1e130, 0};
        const double right[] = {1.0, 1e130, 1, -1e-130, 1e250};
        for (int size = 0; size <= 5; ++size)
        {
            x87_cert_dd_t expected, actual;
            CHECK(x87_cert_dd_dot_backward(left, right, size, &expected));
            CHECK((ivp_row_product<false, false>(left, right, size, &actual)));
            CHECK(actual.hi == expected.hi && actual.lo == expected.lo && actual.err == expected.err);
            CHECK(x87_cert_dd_dot_forward(left, right, size, &expected));
            CHECK((ivp_row_product<true, false>(left, right, size, &actual)));
            CHECK(actual.hi == expected.hi && actual.lo == expected.lo && actual.err == expected.err);
        }
        x87_cert_dd_t refused;
        CHECK((!ivp_row_product<false, false>(left, right, X87_CERT_DOT_MAX_COUNT + 1, &refused)));
        CHECK(ivp_direct_float_difference(1, 0.25f));
        CHECK(!ivp_direct_float_difference(1, 1.0f / (1u << 20) / (1u << 20)));
        CHECK(ivp_direct_float_difference(1, 1.0f / (1u << 28) / (1u << 28)));
        double first[] = {1, 2, 3, 4, 1e150}, second[] = {6, 1e150};
        ivp_scale_rows(2, first, 5, second, 2, IVP_X87_Control::current());
        CHECK(first[2] == 1.5 && first[4] == 0.5e150 && second[0] == 3 && second[1] == first[4]);
    }
#if defined(__x86_64__) || defined(_M_X64)
    if (IVP_X87_Control::has_lanes())
    {
        double source_row[11], destination[11];
        for (int i = 0; i < 11; ++i)
        {
            source_row[i] = i == 6 ? 1e150 : 2;
            destination[i] = 1;
        }
        CHECK(ivp_try_add_row(destination, source_row, 0.5, 11, false) == 4);
        for (int i = 0; i < 11; ++i) CHECK(destination[i] == (i < 4 ? 2 : 1));
        source_row[6] = 2;
        CHECK(ivp_try_add_row(destination + 4, source_row + 4, 0.5, 7, true) == 7);
        for (int i = 0; i < 11; ++i) CHECK(destination[i] == 2);
        const double source[4] = {2, 4, 6, 8};
        for (int count = 1; count <= 4; ++count)
        {
            double row[5] = {1, 1, 1, 1, -3};
            CHECK(ivp_try_add_row(row, source, 0.5, count));
            CHECK(ivp_try_scale_row(row, IVP_X87_Certified::pair(0.5), count));
            for (int j = 0; j < 4; ++j)
                CHECK(row[j] == (j < count ? (j + 2) * 0.5 : 1));
            CHECK(row[4] == -3);
        }
    }
#endif
    if (std::getenv("IVP_X87_PORTABLE"))
        CHECK(!IVP_X87_Control::has_lanes());
#endif
#if IVP_X87_CERTIFICATES && defined(__aarch64__)
    double pair[3] = {4.0, 8.0, 17.0};
    const double increment[2] = {2.0, 6.0};
    CHECK(ivp_try_add_row(pair, increment, 0.5));
    CHECK(pair[0] == 5.0 && pair[1] == 11.0);
    const IVP_X87_Pair half = {0.5, 0, 0};
    CHECK(ivp_try_scale_row(pair, half));
    CHECK(pair[0] == 2.5 && pair[1] == 5.5 && pair[2] == 17.0);
#endif
    IVP_Great_Matrix_Many_Zero big;
    IVP_Great_Matrix_Many_Zero sub;
    initialize_matrix(&big, 3);
    initialize_matrix(&sub, 2);

    for (int row = 0; row < 3; ++row)
    {
        for (int column = 0; column < 3; ++column)
        {
            big.matrix_values[row * big.aligned_row_len + column] =
                row * 3 + column + 1;
        }
    }

    IVP_DOUBLE packed[9];
    IVP_DOUBLE desired[3];
    big.copy_matrix(packed, desired);
    int positions[2] = {0, 2};
    big.copy_to_sub_matrix(packed, &sub, positions);

    CHECK(sub.matrix_values[0] == 1.0);
    CHECK(sub.matrix_values[1] == 3.0);
    CHECK(sub.matrix_values[sub.aligned_row_len] == 7.0);
    CHECK(sub.matrix_values[sub.aligned_row_len + 1] == 9.0);

    destroy_matrix(&big);
    destroy_matrix(&sub);

    // Elimination starting at column one must leave the next row intact.
    initialize_matrix(&big, 4);
    const int stride = big.aligned_row_len;
    big.matrix_values[stride + 1] = 2.0;
    big.matrix_values[2 * stride + 1] = 4.0;
    big.matrix_values[2 * stride + 2] = 3.0;
    big.matrix_values[3 * stride + 2] = 7.0;
    big.add_multiple_line(1, 2, -2.0);
    CHECK(big.matrix_values[2 * stride + 1] == 0.0);
    CHECK(big.matrix_values[3 * stride + 2] == 7.0);
    destroy_matrix(&big);
#if IVP_ENABLE_X87_EMULATION && IVP_VECFPU_SIZE == 1
    {
        const double row[3] = {1.0, 0.5, 0.125}, x[3] = {1, 2, -8};
        CHECK(ivp_small_residual(row, x, 3, 0.5, 0.5, 1e-4));
        CHECK(!ivp_small_residual(row, x, 3, 0, 0, 1e-4));
        CHECK(!ivp_small_residual(row, x, 3, 0.5, 0, 0.5));
        const double large[3] = {1e90, -5e89, 0};
        CHECK(!ivp_small_residual(large, x, 3, 0, 0, 1e-4));
    }
    // These cancellations exercise the 64-bit significand. A 32-bit
    // runtime can enter with a 53-bit x87 control word.
    IVP_FPU_Precision_Scope extended(64);
    IVP_Incr_L_U_Matrix lu;
    lu.MATRIX_EPS = 1e-9;
    lu.n_sub = lu.aligned_row_len = 9;
    initialize_matrix(&big, 3);
    big.matrix_values[0] = 1;
    big.matrix_values[1] = 1.0 / (1u << 27) / (1u << 28);
    big.matrix_values[2] = -1;
    for (int i = 0; i < 3; ++i) big.desired_vector[i] = 1;
    big.mult_aligned();
    CHECK(big.result_vector[0] == big.matrix_values[1]);
    {
        IVP_FPU_Precision_Scope reduced(53);
        big.mult_aligned();
        CHECK(big.result_vector[0] == 0);
    }
    destroy_matrix(&big);

    double upper[9] = {0, 1, 1.0 / (1u << 27) / (1u << 28)};
    double output[3], temporary[3] = {1, 1, 1};
    lu.n_sub = lu.aligned_row_len = 3;
    lu.U_matrix = upper;
    lu.out_vec = output;
    lu.temp_vec = temporary;
    lu.solve_vec_with_U();
    CHECK(output[0] == -upper[2] && output[1] == 1 && output[2] == 1);
    lu.n_sub = lu.aligned_row_len = 9;
    double row[9], expected_row[9];
    lu.L_matrix = row;
    IVP_X87_Arithmetic model(IVP_X87_Control::current());
    {
        // The reciprocal is extended. Multiplying by its double store
        // would differ on ties in the final rounding.
        double values[18], reference[18];
        const IVP_U_Float80 scale = model.divide(model.load(1.0), model.load(3.0));
        for (int i = 0; i < 18; ++i)
        {
            values[i] = double(i - 9);
            reference[i] = model.store_double(model.multiply(scale, model.load(values[i])));
        }
        ivp_scale_rows(3, values, 18);
        for (int i = 0; i < 18; ++i) CHECK(values[i] == reference[i]);
    }
    for (int sample = 1; sample <= 1000; ++sample)
    {
        const double divisor = 1.0 + sample / 128.0;
        const IVP_U_Float80 inverse = model.divide(model.load(1.0), model.load(divisor));
        row[0] = divisor;
        for (int i = 1; i < 9; ++i)
        {
            row[i] = 0.125 + double(i * sample) / 97.0;
            expected_row[i] = model.store_double(model.multiply(inverse, model.load(row[i])));
        }
        CHECK(lu.normize_row_L(0) == IVP_OK);
        CHECK(row[0] == 1.0);
        for (int i = 1; i < 9; ++i) CHECK(row[i] == expected_row[i]);
    }

    initialize_matrix(&big, 3);
    big.MATRIX_EPS = 1e-9;
    for (int sample = 1; sample <= 256; ++sample)
    {
        for (int axis = 0; axis < 3; ++axis)
            big.matrix_values[axis * big.aligned_row_len + axis] = 1;
        big.matrix_values[0] = 3;
        big.matrix_values[1] = 1;
        big.matrix_values[2] = sample / 97.0;
        big.desired_vector[0] = 1;
        big.desired_vector[1] = 1;
        big.desired_vector[2] = 1;
        const IVP_U_Float80 difference = model.subtract(model.load(1), model.load(big.matrix_values[2]));
        const double expected = model.store_double(model.divide(model.subtract(difference, model.load(1)), model.load(3)));
        CHECK(big.solve_lower_null_matrix() == IVP_OK);
        CHECK(big.result_vector[0] == expected);
    }
    destroy_matrix(&big);

    // (-0 - (-1 * +0)) / -2 gives -0. Skipping the product gives +0.
    initialize_matrix(&big, 2);
    big.MATRIX_EPS = 1e-9;
    big.matrix_values[0] = -2;
    big.matrix_values[1] = -1;
    big.matrix_values[big.aligned_row_len + 1] = 1;
    big.desired_vector[0] = -0.0;
    big.desired_vector[1] = 0.0;
    CHECK(big.solve_lower_null_matrix() == IVP_OK);
    const double negative_zero = -0.0;
    CHECK(memcmp(&big.result_vector[0], &negative_zero, sizeof(double)) == 0);
    destroy_matrix(&big);

    initialize_matrix(&big, 2);
    big.MATRIX_EPS = 1e-9;
    big.matrix_values[0] = 3;
    big.matrix_values[1] = 1;
    big.matrix_values[big.aligned_row_len] = 1;
    big.matrix_values[big.aligned_row_len + 1] = 2;
    big.desired_vector[0] = 4;
    big.desired_vector[1] = 3;
    big.result_vector[0] = 1;
    big.result_vector[1] = 1;
    CHECK(big.matrix_check_unequation_line(0) == IVP_OK);
    big.result_vector[1] = 0;
    CHECK(big.matrix_check_unequation_line(0) == IVP_FAULT);
    big.transform_to_lower_null_triangle();
    CHECK(big.matrix_values[big.aligned_row_len + 1] == 5.0 / 3.0);
    destroy_matrix(&big);

    // Reduced precision rounds the midpoint product to one before the
    // addition. Check every element of a row that cannot use certificates.
    {
        IVP_FPU_Precision_Scope reduced(53);
        const double d = 1.0 / 134217728;
        initialize_matrix(&big, 5);
        for (int j = 0; j < 5; ++j)
        {
            big.matrix_values[j] = 1 - d;
            big.matrix_values[big.aligned_row_len + j] = -1;
        }
        big.desired_vector[0] = 1 - d;
        big.desired_vector[1] = -1;
        big.add_multiple_line(0, 1, 1 + d);
        CHECK(big.desired_vector[1] == 0);
        for (int j = 0; j < 5; ++j) CHECK(big.matrix_values[big.aligned_row_len + j] == 0);
        destroy_matrix(&big);
    }

    // A refused group still has to process each following element once.
    initialize_matrix(&big, 9);
    for (int i = 0; i < 9; ++i)
    {
        big.matrix_values[i] = i == 3 ? 1e150 : 2.0;
        big.matrix_values[big.aligned_row_len + i] = 0.5;
    }
    big.add_multiple_line(0, 1, 0.5);
    for (int i = 0; i < 9; ++i)
        CHECK(big.matrix_values[big.aligned_row_len + i] == (i == 3 ? 5e149 : 1.5));
    destroy_matrix(&big);

    // The low product bits decide the cancellation. Keep sentinels
    // around the row and exercise every possible short tail.
    for (int size = 2; size <= 17; ++size)
    {
        initialize_matrix(&big, size);
        const double step = 1.0 / 134217728.0;
        const double factor = 1.0 + step;
        const int last = (size - 1) * big.aligned_row_len;
        IVP_X87_Arithmetic fp(IVP_X87_Control::current());
        double expected[17];
        for (int i = 0; i < size; ++i)
        {
            const double a = (i & 1) ? 1.0 - step : i + 0.125;
            const double b = (i & 1) ? -1.0 : 0.75;
            big.matrix_values[i] = a;
            big.matrix_values[last + i] = b;
            expected[i] = fp.store_double(fp.add(fp.multiply(fp.load(a), fp.load(factor)), fp.load(b)));
        }
        big.add_multiple_line(0, size - 1, factor);
        for (int i = 0; i < size; ++i) CHECK(big.matrix_values[last + i] == expected[i]);
        CHECK(big.matrix_values[1] == 1.0 - step);
        destroy_matrix(&big);
    }
#endif
    return 0;
}
