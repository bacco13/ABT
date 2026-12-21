//! `#[derive(BusData)]`.
//!
//! Replaces the C++ `Reflect()` — a tuple of names and member pointers,
//! written by hand for every struct — with the field list the compiler
//! already has. The generated code registers each field under its dotted
//! name at its offset within the root struct; what a field *is* decides how
//! it registers, through the `Register` trait, so nested structs, arrays and
//! plain types need no annotation.

use proc_macro::TokenStream;
use quote::quote;
use syn::{parse_macro_input, Data, DeriveInput, Fields};

#[proc_macro_derive(BusData, attributes(bus))]
pub fn derive_bus_data(input: TokenStream) -> TokenStream {
    let input = parse_macro_input!(input as DeriveInput);
    let name = &input.ident;

    let fields = match &input.data {
        Data::Struct(s) => match &s.fields {
            Fields::Named(named) => named.named.clone(),
            _ => {
                return syn::Error::new_spanned(name, "BusData needs named fields")
                    .to_compile_error()
                    .into()
            }
        },
        _ => {
            return syn::Error::new_spanned(name, "BusData is for structs")
                .to_compile_error()
                .into()
        }
    };

    // A bus struct takes one parameter — the type the model computes with —
    // as the C++ templates everything on `T`. The same struct is then a
    // real-time one over plain doubles or a differentiated one over active
    // values, chosen where it is used and nowhere else.
    let declared = !input.generics.params.is_empty();
    let (impl_generics, ty_generics, where_clause) = input.generics.split_for_impl();
    let model_param = input.generics.type_params().next().map(|p| p.ident.clone());
    let (impl_head, type_ref, trait_args) = match (declared, &model_param) {
        (true, Some(m)) => (quote!(#impl_generics), quote!(#name #ty_generics), quote!(#m)),
        (true, None) => {
            return syn::Error::new_spanned(
                name,
                "a generic bus struct takes the model type, as `struct Data<M: ModelType>`",
            )
            .to_compile_error()
            .into()
        }
        // A struct with no numbers in it needs no parameter of its own.
        (false, _) => (
            quote!(<M: ::fabrica::types::ModelType>),
            quote!(#name),
            quote!(M),
        ),
    };
    let where_clause = if declared { quote!(#where_clause) } else { quote!() };

    // One registration per field. The offset is taken from a dangling
    // instance without reading it, which is how `offset_of!` is written
    // before Rust 1.77 makes it a built-in.
    let registrations = fields.iter().map(|f| {
        let ident = f.ident.as_ref().expect("named");
        let ty = &f.ty;
        let field_name = rename(f, &ident.to_string());
        quote! {
            {
                let offset = {
                    let uninit = ::core::mem::MaybeUninit::<Self>::uninit();
                    let base = uninit.as_ptr();
                    // No field is read: only its address is taken.
                    let field = unsafe { ::core::ptr::addr_of!((*base).#ident) };
                    (field as usize) - (base as usize)
                };
                <#ty as ::fabrica::bus::Register<#trait_args>>::register(
                    &::fabrica::bus::join(prefix, #field_name),
                    base + offset,
                    layout,
                );
            }
        }
    });

    quote! {
        impl #impl_head ::fabrica::bus::BusData<#trait_args>
            for #type_ref #where_clause
        {
            fn register_fields(
                prefix: &str,
                base: usize,
                layout: &mut ::fabrica::bus::Layout,
            ) {
                #(#registrations)*
            }
        }

        // ...and so a struct can be a field of another struct.
        impl #impl_head ::fabrica::bus::Register<#trait_args>
            for #type_ref #where_clause
        {
            fn register(
                name: &str,
                offset: usize,
                layout: &mut ::fabrica::bus::Layout,
            ) {
                <Self as ::fabrica::bus::BusData<#trait_args>>::register_fields(
                    name, offset, layout,
                );
            }
        }
    }
    .into()
}

/// `#[bus(name = "...")]` renames a field on the bus, for a name that is not
/// a valid Rust identifier — `n_X_road`, or one that clashes with a keyword.
fn rename(field: &syn::Field, default: &str) -> String {
    for attr in &field.attrs {
        if !attr.path().is_ident("bus") {
            continue;
        }
        let mut found = None;
        let _ = attr.parse_nested_meta(|meta| {
            if meta.path.is_ident("name") {
                let value = meta.value()?;
                let lit: syn::LitStr = value.parse()?;
                found = Some(lit.value());
            }
            Ok(())
        });
        if let Some(name) = found {
            return name;
        }
    }
    default.to_string()
}
