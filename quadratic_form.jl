using GLMakie
using LinearAlgebra

rotation(θ) = [cos(θ) -sin(θ); sin(θ) cos(θ)]

function build_A(θ, λ1, λ2)
    R = rotation(θ)
    return Symmetric(R * Diagonal([λ1, λ2]) * R')
end

fig = Figure(size=(1000, 820))
ax  = Axis(fig[1, 1], aspect=DataAspect(), xlabel="x", ylabel="y",
           title="quadratic form x'Ax visualization")

sg = SliderGrid(fig[2, 1],
    (label="θ",  range=0:0.01:π,    startvalue=π/6),
    (label="λ₁", range=0.1:0.1:5.0, startvalue=1.0),
    (label="λ₂", range=0.1:0.1:5.0, startvalue=3.0),
    (label="c",  range=0.1:0.1:8.0, startvalue=2.0),
)
θ_s, λ1_s, λ2_s, c_s = [s.value for s in sg.sliders]

xs = ys = LinRange(-3.5, 3.5, 400)

# explicit formula avoids per-point allocation on 160k grid points
Z = @lift begin
    A = build_A($θ_s, $λ1_s, $λ2_s)
    a, b, d = A[1,1], A[1,2], A[2,2]
    [a*x^2 + 2b*x*y + d*y^2 for y in ys, x in xs]
end

hm = heatmap!(ax, xs, ys, Z, colormap=:plasma)
Colorbar(fig[1, 2], hm, label="x'Ax")

# 背景等值线族
contour!(ax, xs, ys, Z,
    levels=collect(0.5:0.5:8.0),
    color=:white, linewidth=0.7, alpha=0.4)

# 高亮椭圆 x'Ax = c
contour!(ax, xs, ys, Z,
    levels=@lift([$c_s]),
    color=:cyan, linewidth=3)

# 特征向量半轴箭头，箭头尖端刚好落在高亮椭圆上
dirs = @lift begin
    vals, vecs = eigen(build_A($θ_s, $λ1_s, $λ2_s))
    c = $c_s
    [sign * Vec2f(vecs[:, i] * sqrt(c / vals[i]))
     for i in 1:2 for sign in (1, -1)]
end

arrows2d!(ax, fill(Point2f(0, 0), 4), dirs,
          color=[:yellow, :yellow, :orange, :orange],
          tiplength=0.15, shaftwidth=3)

display(fig)
