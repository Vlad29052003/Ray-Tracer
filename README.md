# Ray Tracer

C++/OpenGL ray tracer built as a 3-person team project for Computer Graphics at TU Delft.

## Features

- **BVH acceleration** using Surface Area Heuristic (SAH) with binning
- **Recursive ray tracing** for reflections, transparency/refraction, and glossy reflections
- **Rendering & post-processing**: shading models, interpolation, texture mapping, shadows, multisampling (anti-aliasing), depth of field, and bloom
- **Interactive UI & visual debugging**: toggle features and parameters live, render scenes to file, press `R` in rasterization mode to cast debug rays, and press `D` for depth-of-field debugging

## Building & Running

Requires Visual Studio and an OpenGL-capable GPU.

1. Open the solution in Visual Studio.
2. Select the **Release** build configuration.
3. Build and run.
