//! Building a model's components by name.
//!
//! A configuration names a component — `"pacejka"`, or one of its aliases —
//! and the factory produces it. The C++ holds a variant over a compile-time
//! list of component types, with a metadata table built at compile time and
//! searched by name or alias. This keeps that shape: the list is fixed when
//! the factory is declared, the metadata is a `const` table, and construction
//! is a jump through a table of constructors rather than a virtual call
//! through a registry that could hold anything.
//!
//! ```ignore
//! factory! {
//!     pub TyreFactory<M, Data<M>> {
//!         group "tyre", key "tyre_model";
//!         "pacejka" ["mf", "magic_formula"] default => Pacejka::new,
//!         "brush"   ["physical"]                    => Brush::new,
//!     }
//! }
//! ```

use core::fmt;

/// Which corner a component belongs to, when one is built per corner.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Corner {
    FrontLeft,
    FrontRight,
    RearLeft,
    RearRight,
    All,
}

/// Which axle, when one is built per axle.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Axle {
    Front,
    Rear,
}

impl Corner {
    /// The four corners, in the order the C++ enumerates them.
    pub const EACH: [Corner; 4] =
        [Corner::FrontLeft, Corner::FrontRight, Corner::RearLeft, Corner::RearRight];

    /// The axle a corner sits on.
    pub fn axle(self) -> Axle {
        match self {
            Corner::FrontLeft | Corner::FrontRight => Axle::Front,
            _ => Axle::Rear,
        }
    }

    /// The short name a bus path uses: `fl`, `fr`, `rl`, `rr`.
    pub fn short_name(self) -> &'static str {
        match self {
            Corner::FrontLeft => "fl",
            Corner::FrontRight => "fr",
            Corner::RearLeft => "rl",
            Corner::RearRight => "rr",
            Corner::All => "all",
        }
    }
}

impl Axle {
    pub const EACH: [Axle; 2] = [Axle::Front, Axle::Rear];

    pub fn short_name(self) -> &'static str {
        match self {
            Axle::Front => "f",
            Axle::Rear => "r",
        }
    }
}

/// What is known about a component without building one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ComponentMetadata {
    /// The family it belongs to — "tyre", "damper".
    pub group: &'static str,
    /// The configuration key that selects within the group.
    pub configuration_key: &'static str,
    /// Its own name.
    pub class_name: &'static str,
    /// Whether it is chosen when the configuration says nothing.
    pub default_type: bool,
    /// Other names it answers to.
    pub aliases: &'static [&'static str],
    /// Depth in the component hierarchy; 1 is a leaf.
    pub hierarchy_depth: usize,
}

impl ComponentMetadata {
    /// Whether this component answers to a name.
    pub fn answers_to(&self, name: &str) -> bool {
        self.class_name == name || self.aliases.contains(&name)
    }
}

impl fmt::Display for ComponentMetadata {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}/{}", self.group, self.class_name)?;
        if self.default_type {
            write!(f, " (default)")?;
        }
        if !self.aliases.is_empty() {
            write!(f, " [{}]", self.aliases.join(", "))?;
        }
        Ok(())
    }
}

/// Why a component could not be built.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FactoryError {
    /// No component in the list answers to that name.
    Unknown { requested: String, admitted: String },
    /// The configuration named nothing and the list has no default.
    NoDefault { group: &'static str },
}

impl fmt::Display for FactoryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            FactoryError::Unknown { requested, admitted } => {
                write!(f, "no component called `{requested}`; this factory admits {admitted}")
            }
            FactoryError::NoDefault { group } => {
                write!(f, "the `{group}` factory has no default component")
            }
        }
    }
}

impl std::error::Error for FactoryError {}

/// Every name a factory accepts, for an error message.
pub fn admitted_values(metadata: &[ComponentMetadata]) -> String {
    let mut names: Vec<String> = Vec::new();
    for meta in metadata {
        names.push(meta.class_name.to_string());
        names.extend(meta.aliases.iter().map(|a| a.to_string()));
    }
    names.join(", ")
}

/// Declare a factory over a fixed list of components.
///
/// The list is closed at compile time, as the C++ variant is: the metadata is
/// a `const` table and the components become one enum, so the call after
/// construction is a match rather than an indirect call — which is what
/// `std::visit` over the variant buys there.
///
/// ```ignore
/// factory! {
///     pub TyreFactory<M, Data<M>> as Tyre {
///         group "tyre", key "tyre_model";
///         Pacejka: "pacejka" ["mf", "magic_formula"] default,
///         Brush:   "brush"   ["physical"] => Brush::with_bristles,
///     }
/// }
/// ```
///
/// A component is built with `Default::default` unless a constructor is
/// given after `=>`.
#[macro_export]
macro_rules! factory {
    (
        $(#[$meta:meta])*
        $vis:vis $name:ident<$model:ident, $bus:ty> as $variant:ident {
            group $group:literal, key $key:literal;
            $(
                $case:ident $(<$generic:ident>)? : $class:literal
                $([ $($alias:literal),* $(,)? ])?
                $($default:ident)?
                $(=> $ctor:expr)?
            ),* $(,)?
        }
    ) => {
        /// Every component this factory can build, as one type.
        ///
        /// A component may be generic over the model type — a table holds
        /// the model's own scalar — so the enum is too, and carries a hidden
        /// variant for the case where no component uses it.
        #[derive(Debug)]
        $vis enum $variant<$model: $crate::types::ModelType> {
            $( $case($case $(<$generic>)?), )*
            #[doc(hidden)]
            _Never(::core::marker::PhantomData<$model>),
        }

        impl<$model: $crate::types::ModelType> $crate::model::BaseModel for $variant<$model> {
            fn name(&self) -> &str {
                match self {
                    $( Self::$case(c) => $crate::model::BaseModel::name(c), )*
                    Self::_Never(_) => unreachable!("the hidden variant is never built"),
                }
            }
            fn description(&self) -> $crate::model::ModelDescription {
                match self {
                    $( Self::$case(c) => $crate::model::BaseModel::description(c), )*
                    Self::_Never(_) => unreachable!("the hidden variant is never built"),
                }
            }
        }

        impl<$model: $crate::types::ModelType> $crate::model::SubModel<$model, $bus>
            for $variant<$model>
        where
            $( $case $(<$generic>)?: $crate::model::SubModel<$model, $bus>, )*
        {
            fn parametrize(&mut self, bus: &mut $crate::bus::Bus<$bus>) {
                match self {
                    $( Self::$case(c) => c.parametrize(bus), )*
                    Self::_Never(_) => unreachable!("the hidden variant is never built"),
                }
            }
            fn evaluate(&mut self, bus: &mut $crate::bus::Bus<$bus>) {
                match self {
                    $( Self::$case(c) => c.evaluate(bus), )*
                    Self::_Never(_) => unreachable!("the hidden variant is never built"),
                }
            }
        }

        $(#[$meta])*
        $vis struct $name;

        impl $name {
            /// What this factory can build, in declaration order.
            pub const METADATA: &'static [$crate::factory::ComponentMetadata] = &[
                $(
                    $crate::factory::ComponentMetadata {
                        group: $group,
                        configuration_key: $key,
                        class_name: $class,
                        default_type: $crate::factory_flag!($($default)?),
                        aliases: &[ $($($alias),*)? ],
                        hierarchy_depth: 1,
                    },
                )*
            ];

            /// Build the component that answers to `name`.
            pub fn create<$model: $crate::types::ModelType>(name: &str)
                -> ::core::result::Result<$variant<$model>, $crate::factory::FactoryError>
            {
                $(
                    if $class == name || [ $($($alias),*)? ].contains(&name) {
                        return ::core::result::Result::Ok(
                            $variant::$case(
                                $crate::factory_construct!($case $(<$generic>)? $(, $ctor)?)
                            )
                        );
                    }
                )*
                ::core::result::Result::Err($crate::factory::FactoryError::Unknown {
                    requested: name.to_string(),
                    admitted: $crate::factory::admitted_values(Self::METADATA),
                })
            }

            /// Build the default component of this group.
            pub fn create_default<$model: $crate::types::ModelType>()
                -> ::core::result::Result<$variant<$model>, $crate::factory::FactoryError>
            {
                match Self::METADATA.iter().find(|m| m.default_type) {
                    ::core::option::Option::Some(m) => Self::create::<$model>(m.class_name),
                    ::core::option::Option::None => {
                        ::core::result::Result::Err($crate::factory::FactoryError::NoDefault {
                            group: $group,
                        })
                    }
                }
            }

            /// Whether a name would build something.
            pub fn knows(name: &str) -> bool {
                Self::METADATA.iter().any(|m| m.answers_to(name))
            }

            /// What this factory admits, for a message to a user.
            pub fn admitted() -> ::std::string::String {
                $crate::factory::admitted_values(Self::METADATA)
            }
        }
    };
}

/// `Default::default`, or the constructor a component declared.
#[macro_export]
#[doc(hidden)]
macro_rules! factory_construct {
    ($case:ident) => {
        <$case as ::core::default::Default>::default()
    };
    ($case:ident<$generic:ident>) => {
        <$case<$generic> as ::core::default::Default>::default()
    };
    ($case:ident, $ctor:expr) => {
        $ctor()
    };
    ($case:ident<$generic:ident>, $ctor:expr) => {
        $ctor()
    };
}

/// Whether a component was marked `default`.
///
/// Anything else in that position is rejected, so a typo is a compile error
/// rather than a component that silently stops being the default.
#[macro_export]
#[doc(hidden)]
macro_rules! factory_flag {
    () => {
        false
    };
    (default) => {
        true
    };
}
