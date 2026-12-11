
sol_dir = joinpath(@__DIR__,"..", "solvers")
include(joinpath(sol_dir,"OneDHeatTransfer.jl"))
using LinearAlgebra,BenchmarkTools
using StaticArrays
using Test
using .OneDHeatTransfer
#@testset begin 
N = 100
f = rand(N)
b = rand(N)
fm1 = @view f[2 : end]
fp1 = @view f[1 : end - 1]
M = Tridiagonal(collect(fm1), collect(f), collect(fp1))



    b0 = copy(b)
    b1 = copy(b)
    b2 = copy(b)

    mul!(b0,M,b)
    N > 5 || @show b0
    a0 = 0.0
    am1 = 1.0
    ap1 = 1.0
    a = 1.0
    OneDHeatTransfer.tridiag_mul!(b1, fm1,f, fp1, a0, am1, a, ap1)
    N > 5 ||@show b1
    OneDHeatTransfer.column_sym_tridiag_mul!(b2, f, a0, a , ap1)
    N > 5 ||@show b2

    @test norm(b1 - b0) ≈ 0 atol=1e-10
    @test norm(b2 - b0) ≈ 0 atol=1e-10

    println("benchmarking ")
    print("mul! : ")
    @btime mul!($b0,$M,$b)
    print("OneDHeatTransfer.tridiag_mul! : ")
    @btime OneDHeatTransfer.tridiag_mul!($b1,$fm1,$f, $fp1,a0, am1, a, ap1)
    print("OneDHeatTransfer.column_sym_tridiag_mul! : ")
    @btime OneDHeatTransfer.column_sym_tridiag_mul!($b,$f,a0,a,ap1) 


    y = rand(N)
    b = rand(N)
#@testset "testing muladd version " begin
     M = Tridiagonal(collect(fm1), collect(f), collect(fp1))


    q0 = copy(b)
    q1 = copy(b)
    q2 = copy(b)

    mul!(q0, M, b, 1.0, 1.0)
    N > 5 || @show q0
    a0 = 0.0
    am1 = 1.0
    ap1 = 1.0
    a = 1.0
    OneDHeatTransfer.tridiag_muladd!(q1,b,fm1,f, fp1, a0, am1, a, ap1)
    N > 5 ||@show q1


    OneDHeatTransfer.column_sym_tridiag_muladd!(q2,b, f, a0, a , ap1)
    N > 5 ||@show q2

    @test norm(q1 - q0) ≈ 0 atol=1e-10
    @test norm(q2 - q0) ≈ 0 atol=1e-10    


#end

@testset "StaticArray tridiagonal methods" begin
    Ns = 15
    Fs = rand(Ns)
    Fm1s = @view Fs[2:end]
    Fp1s = @view Fs[1:end-1]
    bs = rand(Ns)
    cs = rand(Ns)
    a0s, am1s, as, ap1s = 0.3, -0.7, 1.2, 0.6

    static_F = SVector{Ns}(Fs)
    static_Fm1 = SVector{Ns-1}(Fm1s)
    static_Fp1 = SVector{Ns-1}(Fp1s)
    static_b = SVector{Ns}(bs)
    static_c = SVector{Ns}(cs)

    reference_matrix = Tridiagonal(am1s .* Fm1s, a0s .+ as .* Fs, ap1s .* Fp1s)
    reference_sym_matrix = Tridiagonal(ap1s .* Fm1s, a0s .+ as .* Fs, ap1s .* Fp1s)
    static_mul = OneDHeatTransfer.tridiag_mul(
        static_b, static_Fm1, static_F, static_Fp1, a0s, am1s, as, ap1s)
    @test static_mul isa SVector{Ns,Float64}
    @test static_mul ≈ reference_matrix * static_b

    static_sym_mul = OneDHeatTransfer.column_sym_tridiag_mul(
        static_b, static_F, a0s, as, ap1s)
    @test static_sym_mul ≈ reference_sym_matrix * static_b

    muladd_reference = copy(bs)
    OneDHeatTransfer.tridiag_muladd!(
        muladd_reference, cs, Fm1s, Fs, Fp1s, a0s, am1s, as, ap1s)
    static_muladd = OneDHeatTransfer.tridiag_muladd(
        static_b, static_c, static_Fm1, static_F, static_Fp1,
        a0s, am1s, as, ap1s)
    @test static_muladd ≈ muladd_reference

    sym_muladd_reference = copy(bs)
    OneDHeatTransfer.column_sym_tridiag_muladd!(
        sym_muladd_reference, cs, Fs, a0s, as, ap1s)
    static_sym_muladd = OneDHeatTransfer.column_sym_tridiag_muladd(
        static_b, static_c, static_F, a0s, as, ap1s)
    @test static_sym_muladd ≈ sym_muladd_reference

    filled_dl, filled_d, filled_du = OneDHeatTransfer.fill_tridiag(
        static_Fm1, static_F, static_Fp1,
        a0s, am1s, as, ap1s)
    @test filled_dl isa SVector{Ns-1,Float64}
    @test filled_d isa SVector{Ns,Float64}
    @test filled_du isa SVector{Ns-1,Float64}
    @test filled_dl ≈ am1s .* static_Fm1
    @test filled_d ≈ a0s .+ as .* static_F
    @test filled_du ≈ ap1s .* static_Fp1

    k = 2
    dl_seed = SVector{Ns-1}(zeros(Ns-1))
    d_seed = SVector{Ns}(zeros(Ns))
    du_seed = SVector{Ns-1}(zeros(Ns-1))
    static_partial_dl, static_partial_d, static_partial_du =
        OneDHeatTransfer.fill_tridiag(
        dl_seed, d_seed, du_seed, static_Fm1, static_F, static_Fp1,
        a0s, am1s, as, ap1s, k)
    partial_dl = zeros(Ns-1)
    partial_d = zeros(Ns)
    partial_du = zeros(Ns-1)
    partial_dl[k] = am1s * Fm1s[k]
    partial_d[k] = a0s + as * Fs[k]
    partial_du[k] = ap1s * Fp1s[k]
    @test static_partial_dl ≈ partial_dl
    @test static_partial_d ≈ partial_d
    @test static_partial_du ≈ partial_du

    static_sym_partial_dl, static_sym_partial_d, static_sym_partial_du =
        OneDHeatTransfer.fill_tridiag_sym(
        dl_seed, d_seed, du_seed, static_F, a0s, am1s, as, ap1s, k)
    sym_partial_dl = zeros(Ns-1)
    sym_partial_d = zeros(Ns)
    sym_partial_du = zeros(Ns-1)
    sym_partial_d[k] = a0s + as * Fs[k]
    sym_partial_dl[k] = am1s * Fs[k]
    sym_partial_du[k] = ap1s * Fs[k]
    @test static_sym_partial_dl ≈ sym_partial_dl
    @test static_sym_partial_d ≈ sym_partial_d
    @test static_sym_partial_du ≈ sym_partial_du

    rhs0 = rand(Ns)

    dl = rand(Ns-1)
    d = 2.0 .+ rand(Ns)
    du = rand(Ns-1)
    static_d, static_rhs = OneDHeatTransfer.tridiag_ldiv(
        SVector{Ns-1}(dl), SVector{Ns}(d), SVector{Ns-1}(du), SVector{Ns}(rhs0))
    dl_reference, d_reference, du_reference, rhs_vector_reference =
        copy(dl), copy(d), copy(du), copy(rhs0)
    OneDHeatTransfer.tridiag_ldiv!(
        dl_reference, d_reference, du_reference, rhs_vector_reference)
    @test static_d ≈ d_reference
    @test static_rhs ≈ rhs_vector_reference
    @test dl_reference ≈ dl
    @test du_reference ≈ du

    Fbase = 1.0 .+ rand(Ns)
    sym_rhs_reference = copy(rhs0)
    work_reference = zeros(Ns)
    F_reference = copy(Fbase)
    OneDHeatTransfer.column_sym_tridiag_ldiv!(
        sym_rhs_reference, work_reference, F_reference, 0.4, 1.5, 0.8)
    static_sym_rhs, static_work, static_Fbase =
        OneDHeatTransfer.column_sym_tridiag_ldiv(
            SVector{Ns}(rhs0), SVector{Ns}(zeros(Ns)), SVector{Ns}(Fbase),
            0.4, 1.5, 0.8)
    @test static_sym_rhs ≈ sym_rhs_reference
    @test static_work ≈ work_reference
    @test static_Fbase ≈ F_reference

    println("\nStatic-vector vs in-place benchmarks (N=$Ns)")
    Mbench = Tridiagonal(zeros(Ns-1), zeros(Ns), zeros(Ns-1))
    println("fill_tridiag! / fill_tridiag:")
    @btime OneDHeatTransfer.fill_tridiag!($Mbench, $static_Fm1, $static_F, $static_Fp1,
        $a0s, $am1s, $as, $ap1s) seconds=1
    @btime OneDHeatTransfer.fill_tridiag($static_Fm1, $static_F, $static_Fp1,
        $a0s, $am1s, $as, $ap1s) seconds=1

    println("fill_tridiag!(k) / fill_tridiag(k):")
    @btime OneDHeatTransfer.fill_tridiag!($Mbench, $static_Fm1, $static_F, $static_Fp1,
        $a0s, $am1s, $as, $ap1s, $k) seconds=1
    @btime OneDHeatTransfer.fill_tridiag($dl_seed, $d_seed, $du_seed,
        $static_Fm1, $static_F, $static_Fp1, $a0s, $am1s, $as, $ap1s, $k) seconds=1

    println("fill_tridiag_sym!(k) / fill_tridiag_sym(k):")
    @btime OneDHeatTransfer.fill_tridiag_sym!($Mbench, $static_F,
        $a0s, $am1s, $as, $ap1s, $k) seconds=1
    @btime OneDHeatTransfer.fill_tridiag_sym($dl_seed, $d_seed, $du_seed,
        $static_F, $a0s, $am1s, $as, $ap1s, $k) seconds=1

    println("tridiag_mul! / tridiag_mul:")
    @btime OneDHeatTransfer.tridiag_mul!(bbench, $static_Fm1, $static_F, $static_Fp1,
        $a0s, $am1s, $as, $ap1s) setup=(bbench=copy($bs)) seconds=1
    @btime OneDHeatTransfer.tridiag_mul($static_b, $static_Fm1, $static_F, $static_Fp1,
        $a0s, $am1s, $as, $ap1s) seconds=1

    println("column_sym_tridiag_mul! / column_sym_tridiag_mul:")
    @btime OneDHeatTransfer.column_sym_tridiag_mul!(bbench, $static_F, $a0s, $as, $ap1s) setup=(bbench=copy($bs)) seconds=1
    @btime OneDHeatTransfer.column_sym_tridiag_mul($static_b, $static_F, $a0s, $as, $ap1s) seconds=1

    println("tridiag_muladd! / tridiag_muladd:")
    @btime OneDHeatTransfer.tridiag_muladd!(bbench, $static_c, $static_Fm1, $static_F,
        $static_Fp1, $a0s, $am1s, $as, $ap1s) setup=(bbench=copy($bs)) seconds=1
    @btime OneDHeatTransfer.tridiag_muladd($static_b, $static_c, $static_Fm1, $static_F,
        $static_Fp1, $a0s, $am1s, $as, $ap1s) seconds=1

    println("column_sym_tridiag_muladd! / column_sym_tridiag_muladd:")
    @btime OneDHeatTransfer.column_sym_tridiag_muladd!(bbench, $static_c, $static_F,
        $a0s, $as, $ap1s) setup=(bbench=copy($bs)) seconds=1
    @btime OneDHeatTransfer.column_sym_tridiag_muladd($static_b, $static_c, $static_F,
        $a0s, $as, $ap1s) seconds=1

    static_dl, static_d, static_du, static_rhs =
        SVector{Ns-1}(dl), SVector{Ns}(d), SVector{Ns-1}(du), SVector{Ns}(rhs0)
    println("tridiag_ldiv! / tridiag_ldiv:")
    @btime OneDHeatTransfer.tridiag_ldiv!(dlbench, dbench, dubench, rhsbench) setup=(
        dlbench=collect($static_dl); dbench=collect($static_d);
        dubench=collect($static_du); rhsbench=collect($static_rhs)) seconds=1
    @btime OneDHeatTransfer.tridiag_ldiv($static_dl, $static_d, $static_du, $static_rhs) seconds=1

    static_work0 = SVector{Ns}(zeros(Ns))
    static_Fbase = SVector{Ns}(Fbase)
    println("column_sym_tridiag_ldiv! / column_sym_tridiag_ldiv:")
    @btime OneDHeatTransfer.column_sym_tridiag_ldiv!(rhsbench, workbench, Fbench,
        0.4, 1.5, 0.8) setup=(rhsbench=collect($static_rhs); workbench=collect($static_work0);
        Fbench=collect($static_Fbase)) seconds=1
    @btime OneDHeatTransfer.column_sym_tridiag_ldiv($static_rhs, $static_work0,
        $static_Fbase, 0.4, 1.5, 0.8) seconds=1

    @test OneDHeatTransfer.tridiag_sum(
        static_F, static_F, static_F, a0s, am1s, as, ap1s) ≈
        a0s .+ am1s .* static_F .+ as .* static_F .+ ap1s .* static_F
    @test OneDHeatTransfer.tridiag_sum(
        static_Fm1, static_F, static_Fp1, a0s, am1s, as, ap1s, k) ≈
        a0s + am1s * static_Fm1[k] + as * static_F[k] + ap1s * static_Fp1[k]
end

    println("benchmarking Ab + c versions")
    print("mul!")
    @btime mul!($q0,M,$b,1.0,1.0)
    print("OneDHeatTransfer.tridiag_muladd!")
    @btime OneDHeatTransfer.tridiag_muladd!(q1,b,fm1,f, fp1, a0, am1, a, ap1)
    print("OneDHeatTransfer.column_sym_tridiag_muladd!")
    @btime OneDHeatTransfer.column_sym_tridiag_muladd!(q2,b, f, a0, a , ap1)



#@testset "solving tridiagonal tridiag_ldiv! and column_sym_tridiag_ldiv!" begin
    Fbase = rand(N)
    rhs = rand(N)
    a1 = 1.0
    a0 = 1.0
    a = 2.0
    dl = a1 * Fbase[2:end]
    du = a1 * Fbase[1:end-1]
    d = a0 .+ a*Fbase
    M = Tridiagonal(copy(dl),copy(d),copy(du))
    rhs_ldiv = copy(rhs)
    rhs_tridiag = copy(rhs)
    rhs_tridiag_from_tridiagonal = copy(rhs)
    rhs_sym_tridiag = copy(rhs)

    ldiv!(M,rhs_ldiv)
    OneDHeatTransfer.tridiag_ldiv!( copy(dl),copy(d),copy(du), rhs_tridiag)
    OneDHeatTransfer.column_sym_tridiag_ldiv!(rhs_sym_tridiag, copy(Fbase), copy(Fbase), a1, a0, a)
    OneDHeatTransfer.tridiag_ldiv!(Tridiagonal(copy(dl),copy(d),copy(du)), rhs_tridiag_from_tridiagonal)

    @test norm(rhs_ldiv .- rhs_tridiag) ≈ 0 atol=1e-10
    @test norm(rhs_ldiv .- rhs_sym_tridiag) ≈ 0 atol=1e-10
    @test norm(rhs_ldiv .- rhs_tridiag_from_tridiagonal) ≈ 0 atol=1e-10

    println("benchmarking ldiv versions")
    print("ldiv!")
    @btime ldiv!($M, $rhs_ldiv)
    print("tridiag_ldiv!")
    @btime OneDHeatTransfer.tridiag_ldiv!( $(copy(dl)),$(copy(d)),$(copy(du)), $rhs_tridiag)
    print("column_sym_tridiag_ldiv! calling on Tridiagonal")
    @btime OneDHeatTransfer.tridiag_ldiv!($(Tridiagonal(copy(dl),copy(d),copy(du))), $rhs_tridiag_from_tridiagonal)
    print("column_sym_tridiag_ldiv!")
    @btime  OneDHeatTransfer.column_sym_tridiag_ldiv!($rhs_sym_tridiag, $(copy(Fbase)), $(copy(Fbase)), a1, a0, a)

#end
