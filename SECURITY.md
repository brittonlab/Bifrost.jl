# Security

Report a vulnerability privately, through GitHub's private vulnerability reporting: on
[brittonlab/Bifrost.jl](https://github.com/brittonlab/Bifrost.jl), open the Security tab
and choose "Report a vulnerability". Never report one in a public issue.

Bifrost is a numerical library, so a vulnerability is, for example:

- a vulnerability in a dependency, Julia or Python, that Bifrost's use of it exposes;
- a weakness in a GitHub Actions workflow of the repository, such as one that lets a pull
  request reach a token or write to the repository;
- code execution, or a read or write of files, through a crafted input to a Bifrost
  function, in Julia or through the Python API.

A wrong numerical result is a bug; report it in an issue.

Only the latest release is supported.
