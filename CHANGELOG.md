# Changelog

## 0.0.1

- Added `LayoutGenerator`, which reads the shape of every part in a STEP file and saves it to a map.
- Added `Layout`, which combines the map with a bill of materials into the mass, center of gravity and inertia of the vehicle, and gives each part as a component.
- Added `Inertia`, which adds up a layout and whatever is inside the vehicle, and works out the momentum of what moves.
- `Inertia` takes a liquid, a gas, a grain or slosh as a mass and a position.
- Added `Body`, which flies a vehicle or one stage of it with six degrees of freedom.
- Added `Earth`, `Gravity`, `Coriolis` and `Location`, for a flight over a turning Earth with its bulge.
- Added `Freestream`, for the Mach number and the angles of the air.
- Added `StationForce`, for the force of the air at each station of a body.
- Added `SurfaceForce`, for the force of the air on one fin or canard, which follows the part of the layout that it is.
- Added `StaticMargin`, for the center of pressure and the static margin of a body with fins.
- Added `TotalImpulse`.
- Added `ProgressBar`, which shows how far a Monte Carlo is.
- FullFlow 6.0.0 or newer is needed.
