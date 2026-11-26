# StreamingRecurrenceAnalysis.jl

**Archived.** This package is no longer developed. It is replaced by
[NearRecurrences.jl](https://github.com/Davide-Lasagna-s-Lab/NearRecurrences.jl).

NearRecurrences.jl searches the near recurrences of a simulation as it runs, as this package did. It
keeps the last samples in a ring buffer, so that the trajectory is integrated once for every window of
periods, and the stretch of each recurrence is still there when the recurrence is returned. The
shooting points of a search are then the simulation's own states.

This package iterates over the rows of the matrix of distances of a stream `x_{k+1} = g(x_k)`
(`streamdistmat`), flags the entries that are strict minima over their eight neighbours, and filters
them with a predicate (`recurrences`). The stream view (`streamview`) holds the last states of the
stream without allocation. The tests run on the logistic map.
