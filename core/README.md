# LibEphemeris Rust core

`libephemeris-core` provides native astronomical calculation. Public computation
lives in `libephemeris_core::api`; native resource configuration and advanced
integration live in `context`, `config` and `native`.

Version **2.0.0** prepares the stable Rust core. Registry publication is separate
from Python wheel publication. Once available on crates.io:

```sh
cargo add libephemeris-core@2.0.0 --features bundled-data,analytical
```

From a source checkout's workspace root:

```sh
cargo check --locked -p libephemeris-core
cargo test --locked -p libephemeris-core
cargo build --release --locked -p libephemeris-core --features bundled-data,nbody
```

Default features are empty and require no Python. `bundled-data` statically
embeds the unchanged base image through the project-owned data-only package
`libephemeris-core-data`. Enable `analytical` separately to stream embedded
DE441-H1 coefficients without external assets. `nbody` enables native propagation.
`native-nbody` is an alias. `python-internals` is an unstable binding bridge,
not an application interface. The declared MSRV is Rust 1.86.

The root workspace retains common build profiles and the lockfile. This
subdirectory owns the crate manifest, source, Rust integration tests/examples,
and actual upstream dependency notices. `data/` is the optional dataset crate,
not another calculation engine or shared API facade.

See the [primary API guide](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/rust.md),
[getting started](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/installation.md)
and [source register](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/sources.md).
Project distribution terms are AGPL-3.0; complete texts accompany the archive.
For private licensing inquiries, see the [project contact](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/README.md#license);
requests are evaluated case by case.
