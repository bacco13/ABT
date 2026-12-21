//! What can go wrong with a model.
//!
//! A port of `model_exceptions.hpp`: three kinds of failure, kept apart
//! because they happen at different times and a caller does different things
//! about each.

use std::fmt;

/// A model could not be built.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ModelConstructionError {
    pub model: String,
    pub reason: String,
}

/// A model could not be parametrised.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParametrizationError {
    pub model: String,
    pub parameter: String,
    pub reason: String,
}

/// A model failed while running.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ModelExecutionError {
    pub model: String,
    pub reason: String,
}

impl fmt::Display for ModelConstructionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "`{}` could not be built: {}", self.model, self.reason)
    }
}

impl fmt::Display for ParametrizationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "`{}` could not be parametrised: `{}` {}",
            self.model, self.parameter, self.reason
        )
    }
}

impl fmt::Display for ModelExecutionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "`{}` failed while running: {}", self.model, self.reason)
    }
}

impl std::error::Error for ModelConstructionError {}
impl std::error::Error for ParametrizationError {}
impl std::error::Error for ModelExecutionError {}

/// Any of the three, for a caller that handles them together.
#[derive(Clone, Debug, PartialEq)]
pub enum ModelError {
    Construction(ModelConstructionError),
    Parametrization(ParametrizationError),
    Execution(ModelExecutionError),
    Configuration(crate::parser::ConfigurationError),
    Factory(crate::factory::FactoryError),
}

impl fmt::Display for ModelError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ModelError::Construction(e) => e.fmt(f),
            ModelError::Parametrization(e) => e.fmt(f),
            ModelError::Execution(e) => e.fmt(f),
            ModelError::Configuration(e) => e.fmt(f),
            ModelError::Factory(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for ModelError {}

macro_rules! from {
    ($variant:ident, $type:ty) => {
        impl From<$type> for ModelError {
            fn from(e: $type) -> Self {
                ModelError::$variant(e)
            }
        }
    };
}

from!(Construction, ModelConstructionError);
from!(Parametrization, ParametrizationError);
from!(Execution, ModelExecutionError);
from!(Configuration, crate::parser::ConfigurationError);
from!(Factory, crate::factory::FactoryError);
