//! The modelling framework: the data bus, the model types, and the machinery
//! around them.
//!
//! A port of the C++ framework. The bus is the fundamental piece — everything
//! a model exposes is a name on it, gettable, settable and differentiable
//! from outside.

pub mod bus;
pub mod error;
pub mod factory;
pub mod logging;
pub mod parser;
pub mod wrapper;
pub mod math;
pub mod model;
pub mod types;

pub use bus::{Bus, BusData, Layout, MatrixInfo, ScalarHandle, VectorInfo};
pub use model::{BaseModel, ModelDescription, SubModel, TopLevelModel};
pub use error::{
    ModelConstructionError, ModelError, ModelExecutionError, ParametrizationError,
};
pub use factory::{Axle, ComponentMetadata, Corner, FactoryError};
pub use logging::Logger;
pub use parser::{ConfigurationError, ConfigurationParser};
pub use wrapper::{ModelWrapper, Sparsity};
pub use types::{ModelType, Passive, Tangent};
pub use bus_derive::BusData as DeriveBusData;
