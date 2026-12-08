#ifndef FILE_MESHFUNC
#define FILE_MESHFUNC

/**************************************************************************/
/* File:   meshfunc.hpp                                                   */
/* Author: Johannes Gerstmayr, Joachim Schoeberl                          */
/* Date:   26. Jan. 98                                                    */
/**************************************************************************/

#include <functional>
#include <mydefs.hpp>
#include "meshing3.hpp"
#include "meshtype.hpp"

namespace netgen
{
/*
  Functions for mesh-generations strategies
 */

class Mesh;
// class CSGeometry;

/// Build tet-mesh
DLL_HEADER MESHING3_RESULT MeshVolume (const MeshingParameters & mp, Mesh& mesh3d);

/// Build mixed-element mesh
// MESHING3_RESULT MeshMixedVolume (MeshingParameters & mp, Mesh& mesh3d);

/// Optimize tet-mesh
DLL_HEADER MESHING3_RESULT OptimizeVolume (const MeshingParameters & mp, Mesh& mesh3d);
//                             const CSGeometry * geometry = NULL);

/// Optional replacement for the optimization passes of OptimizeVolume.
/// Returns true if it has optimized the mesh: the native passes are skipped.
/// Returns false or throws: the native passes run, so it must leave the mesh unchanged then.
using VolumeOptimizer = std::function<bool(const MeshingParameters & mp, Mesh & mesh3d)>;

/// Set the volume optimizer for all later OptimizeVolume calls (an empty function restores
/// the native passes). Not synchronized: set it while no mesh is being generated.
DLL_HEADER void SetVolumeOptimizer (VolumeOptimizer optimizer);

DLL_HEADER void RemoveIllegalElements (Mesh & mesh3d, int domain = 0);
DLL_HEADER void ConformToFreeSegments (Mesh & mesh3d, int domain);


enum MESHING_STEP { 
  MESHCONST_ANALYSE = 1,
  MESHCONST_MESHEDGES = 2,
  MESHCONST_MESHSURFACE = 3,
  MESHCONST_OPTSURFACE = 4,
  MESHCONST_MESHVOLUME = 5,
  MESHCONST_OPTVOLUME = 6
};
} // namespace netgen

#endif
