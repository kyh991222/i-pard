# Code
## Name
* No single letter name (include loop counter, but not short loop counter)
* Names should be descriptive and comprehensive.
* Do not use same name.
* Upper Flat case for constant.
* Lower Snake case for variable, subroutine, module, etc.
## Routine
* use `implicit none`
## module
* use `private`
* use `public` in definition (variable)
### use position
* when use other module's variable or routine.
* which position is proper? module or routine?
* env => module (env, mp, const, etc.)
* other => routine (io, etc.)


# Comment and Documentation
## subroutine
* comment for subroutine or module are in front of declare.
## variable
* purpose. (both)
* what values (docu)
* when use. (docu)
## algorithm.
* what algorithm. paper, website, etc. (both)
* expected situation. (code)


# Commit
## Commit message
* More detail in commit message
* start with tag. e.g. `Bugfix:`
## Commit content
* Split huge to smaller independent commits
* use `git mv` when file name or path changed.
* use other commit between code change and indent (if, do, etc.)
